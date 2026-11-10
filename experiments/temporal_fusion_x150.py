"""X-150: fold-clean temporal fusion and ablations on matched P6 support."""
from __future__ import annotations

import argparse
import base64
import hashlib
import html
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
import yaml
from pyproj import Transformer

from insar_wetlands import fusion3 as f3
from insar_wetlands import publication_scoring as scoring
from insar_wetlands.cube.core import WAVELENGTH_MM
from insar_wetlands.fusion import hamon_pet
from insar_wetlands.paths import require_private_hub
from insar_wetlands.publication_prior import (
    fit_surface_prior,
    fit_water_driver,
    surface_training_support,
)
from insar_wetlands.scoring import assert_preregistered
from insar_wetlands.spatial_raft import referenced_observations
from insar_wetlands.temporal_fusion_x150 import (
    driver_pair_increments,
    fit_detectability_model,
    fit_zero_hydro_ou,
    paired_temporal_intervals,
    smooth_point_increments,
)
from insar_wetlands.transect_response import boolean_flags

REPO = Path(__file__).resolve().parents[1]
YEARS = (2021, 2022, 2023, 2024, 2025)
CANDIDATES = [
    "chain",
    "hydro_prior",
    "v3_point_smoother",
    "dual_track_no_hydro",
    "dual_track_no_hydro_same_weights",
    "v3_no_detect",
    "v3_weather_only",
    "hydro_weather_only",
]
SMOOTHER_CANDIDATES = [
    "v3_point_smoother",
    "dual_track_no_hydro",
    "dual_track_no_hydro_same_weights",
    "v3_no_detect",
    "v3_weather_only",
]


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2 ** 20), b""):
            h.update(block)
    return h.hexdigest()


def git(*args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(REPO), *args],
        check=True,
        text=True,
        capture_output=True,
    ).stdout.strip()


def guard(hub: Path, prereg: Path) -> dict:
    """Verify committed code/register and frozen C-081 input hashes before fitting."""
    assert_preregistered(prereg)
    critical = [
        "experiments/temporal_fusion_x150.py",
        "src/insar_wetlands/temporal_fusion_x150.py",
        "src/insar_wetlands/publication_prior.py",
        "src/insar_wetlands/publication_scoring.py",
        "src/insar_wetlands/fusion3.py",
        "src/insar_wetlands/fusion2.py",
    ]
    if git("status", "--porcelain", "--", *critical):
        raise RuntimeError("commit all X-150 source files before fitting")
    for p in critical:
        git("ls-files", "--error-unmatch", p)
    committed = yaml.safe_load(git("show", "HEAD:config/register.yaml"))
    current = yaml.safe_load((REPO / "config/register.yaml").read_text())
    entry = "temporal_fusion_x150"
    if entry not in committed["entries"] or committed["entries"][entry] != current["entries"].get(entry):
        raise RuntimeError("commit the temporal_fusion_x150 register entry before fitting")

    audit_path = hub / "08_deliverables/publication_tests/C-081/inputs_manifest.json"
    audit = json.loads(audit_path.read_text())
    verified = []
    for record in [*audit["files"], *audit["derived_files"]]:
        if record["path"].startswith(("05_code/SAr-adapted/", "scripts/")):
            continue
        p = hub / record["path"]
        if not p.is_file() or p.stat().st_size != record["bytes"] or digest(p) != record["sha256"]:
            raise RuntimeError(f"C-081 frozen input changed: {record['path']}")
        verified.append(record)

    extra_historical = [
        "08_deliverables/fusion_v3/wp5/validation_p6_laser.csv",
        "08_deliverables/insar_full_test/v4_head_to_head/summary.csv",
        "08_deliverables/insar_full_test/v4_head_to_head/winters.csv",
        "08_deliverables/insar_full_test/nested_winter_x135/nested_steps.csv",
    ]
    historical_hashes = []
    for rel in extra_historical:
        p = hub / rel
        if not p.is_file():
            raise FileNotFoundError(f"missing historical comparator table: {rel}")
        historical_hashes.append({"path": rel, "bytes": p.stat().st_size, "sha256": digest(p)})

    return {
        "ticket": "X-150",
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "code_commit": git("rev-parse", "HEAD"),
        "code_worktree": git("status", "--porcelain"),
        "preregistration_sha256": digest(prereg),
        "audit_manifest_sha256": digest(audit_path),
        "verified_frozen_files": verified,
        "historical_comparator_files": historical_hashes,
        "source_hashes": [{"path": p, "sha256": digest(REPO / p)} for p in critical],
        "seed": 1729,
        "bootstrap_draws": 2000,
    }


def read_hourly(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path, low_memory=False)
    d.index = pd.DatetimeIndex(pd.to_datetime(d.pop("time_utc"), utc=True, format="ISO8601"))
    if d.index.has_duplicates or not d.index.is_monotonic_increasing:
        raise ValueError("hourly index must be unique and increasing")
    return d


def daily_inputs(hub: Path, protocol, intervals: list[tuple]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build daily UTC series with positional datum/fill masking."""
    cube = hub / "06_data/cube"
    h = read_hourly(cube / "silver/site_hourly.csv.gz")
    truth = read_hourly(cube / "gold/truth_laser_hourly.csv.gz")
    valid = boolean_flags(truth.laser_ok).fillna(False).to_numpy(bool)
    laser = (truth.laser_surface_cm * 10.0).where(valid)
    water = h.wtd_P6_cm.where(~boolean_flags(h.censored_P6).fillna(True).to_numpy(bool))
    idx = pd.date_range("2020-01-01", "2025-12-31", freq="D", tz="UTC", name="time")
    d = pd.DataFrame(index=idx)
    d["wtd_cm"] = water.resample("D").mean().where(water.resample("D").count() >= 12).reindex(idx)
    d["laser_mm"] = laser.resample("D").mean().where(laser.resample("D").count() >= 12).reindex(idx)
    d["rain_mm"] = h.om_era5_precipitation.resample("D").sum(min_count=20).reindex(idx)
    air = h.om_era5_land_temperature_2m
    temp = air.resample("D").mean().where(air.resample("D").count() >= 20).reindex(idx)
    plots = pd.read_csv(cube / "silver/plot_units.csv").set_index("plot")
    _, lat = Transformer.from_crs(32633, 4326, always_xy=True).transform(
        plots.loc["P6", "E"], plots.loc["P6", "N"]
    )
    d["pet_mm"] = hamon_pet(temp.to_numpy(float), idx.dayofyear.to_numpy(), lat)
    blocked = np.asarray(
        scoring._interval_mask(
            pd.Series(idx),
            pd.Series(idx + pd.Timedelta("1D") - pd.Timedelta("1ns")),
            [*protocol.datum_breaks, *intervals],
        ),
        dtype=bool,
    )
    d["laser_valid"] = d.laser_mm.notna() & ~blocked
    d.loc[~d.laser_valid, "laser_mm"] = np.nan
    d["datum"] = protocol.datum(pd.Series(idx))
    both = d.laser_valid & d.wtd_cm.notna()
    boundary = (
        (both != both.shift())
        | (d.datum != d.datum.shift())
        | (idx.year != pd.Series(idx.year, index=idx).shift())
    )
    d["segment"] = boundary.cumsum().to_numpy(int)
    return d, truth


def calibrate_stable_noise(hub: Path) -> dict[int, dict[int, dict[str, dict]]]:
    """Fit fold-specific CRB noise parameters outside each held-out year."""
    pair_parts, unw_list, coh_list, cc_list = [], [], [], []
    pixels = None
    for period in ("2020_2021", "2022_2024", "2025"):
        for track in ("ascending", "descending"):
            path = hub / f"06_data/cube/gold/mat_pairs_{period}_{track}.nc"
            with xr.open_dataset(path) as ds:
                t1 = pd.DatetimeIndex(pd.to_datetime(ds.t1.values, utc=True))
                t2 = pd.DatetimeIndex(pd.to_datetime(ds.t2.values, utc=True))
                rev = ds.revisit_days.values
                keep = rev.isin([6, 12]) if hasattr(rev, "isin") else np.isin(rev, [6, 12])
                select = np.flatnonzero(keep)
                px = pd.DataFrame(
                    {
                        "hard": ds.st_hard_target.values,
                        "stable": ds.st_stable.values,
                    }
                )
                if pixels is None:
                    pixels = px
                p = pd.DataFrame(
                    {
                        "t1": t1[keep],
                        "t2": t2[keep],
                        "revisit_days": rev[keep],
                        "platforms": ds.platforms.values[keep],
                    }
                )
                state_ok = np.ones(len(p), dtype=bool)
                for root in ("flag_frozen_air", "flag_snow_om", "flag_snow_imgw"):
                    for side in ("t1", "t2"):
                        flag = boolean_flags(pd.Series(ds[f"drv_{root}_{side}"].values[keep]))
                        state_ok &= ~flag.fillna(True).to_numpy(bool)
                wet = [
                    boolean_flags(pd.Series(ds[f"drv_flag_wet_any_{side}"].values[keep]))
                    for side in ("t1", "t2")
                ]
                state_ok &= wet[0].notna().to_numpy() & wet[1].notna().to_numpy()
                plat_ok = p.platforms.str.fullmatch(r"S1[ABC]/S1[ABC]", na=False).to_numpy(bool)
                p["state_valid"] = state_ok & plat_ok
                p["wet"] = wet[0].fillna(False).to_numpy(bool) | wet[1].fillna(False).to_numpy(bool)
                pair_parts.append(p)
                unw_list.append(ds.unw.isel(pair=select).transpose("pair", "pixel").values)
                coh_list.append(ds.coh.isel(pair=select).transpose("pair", "pixel").values)
                cc_list.append(ds.conncomp.isel(pair=select).transpose("pair", "pixel").values)

    pairs = pd.concat(pair_parts, ignore_index=True)
    unw = np.concatenate(unw_list, axis=0)
    coh = np.concatenate(coh_list, axis=0)
    cc = np.concatenate(cc_list, axis=0)
    hard_mask = pixels.hard.eq(1).to_numpy(bool)
    stable_candidates = np.flatnonzero(pixels.stable.eq(1).to_numpy(bool) & ~hard_mask)
    rng = np.random.default_rng(1729)
    picked = rng.choice(stable_candidates, min(600, len(stable_candidates)), replace=False)
    noise_mask = np.zeros(len(pixels), dtype=bool)
    noise_mask[picked] = True

    los, _, _ = referenced_observations(unw, np.ones_like(unw, dtype=float), cc, hard_mask, WAVELENGTH_MM)
    y1 = pairs.t1.dt.year.to_numpy(int)
    y2 = pairs.t2.dt.year.to_numpy(int)

    out: dict[int, dict[int, dict[str, dict]]] = {}
    for year in YEARS:
        out[year] = {}
        for revisit in (6, 12):
            out[year][revisit] = {}
            for wet in (False, True):
                use = (
                    (y1 != year)
                    & (y2 != year)
                    & (pairs.revisit_days.to_numpy(int) == revisit)
                    & pairs.state_valid.to_numpy(bool)
                    & (pairs.wet.to_numpy(bool) == wet)
                )
                e = los[use][:, noise_mask].ravel()
                c = coh[use][:, noise_mask].ravel()
                ok = np.isfinite(e) & np.isfinite(c) & (c > 0) & (c < 1)
                e, c = e[ok], c[ok]
                bins = np.floor(c / 0.05).astype(int)
                centres, sds, counts = [], [], []
                for bin_id in np.unique(bins):
                    vals = e[bins == bin_id]
                    spread = f3.robust_sd(vals)
                    if len(vals) >= 200 and np.isfinite(spread) and spread > 0:
                        centres.append(bin_id * 0.05 + 0.025)
                        sds.append(spread)
                        counts.append(len(vals))
                if len(centres) < 5:
                    raise ValueError(f"insufficient noise bins for year={year} revisit={revisit} wet={wet}")
                fit = f3.fit_noise(np.array(centres), np.array(sds), np.array(counts))
                if not np.isfinite([fit["looks"], fit["floor_mm"]]).all() or fit["looks"] <= 0:
                    raise ValueError("non-physical CRB noise fit")
                out[year][revisit][str(wet)] = {
                    **fit,
                    "bins": len(centres),
                    "samples": int(sum(counts)),
                    "training_pairs": int(use.sum()),
                    "excluded_year": int(year),
                }
    return out


def load_p6_pairs(hub: Path, truth: pd.DataFrame, protocol, intervals: list[tuple]) -> pd.DataFrame:
    """Load P6 pairs with recovered pair-specific look geometry and explicit QC flags."""
    cube = hub / "06_data/cube"
    p = pd.read_csv(cube / "gold/plots_pair.csv.gz", low_memory=False)
    p = p[(p["plot"] == "P6") & (p.grid == "40m") & p.period.isin(["2020_2021", "2022_2024", "2025"])].copy()
    for col in ("t1", "t2"):
        p[col] = pd.to_datetime(p[col], utc=True, format="ISO8601")
    geo = pd.read_csv(hub / "08_deliverables/publication_tests/C-081/pair_geometry.csv")
    geo = geo[geo["plot"] == "P6"]
    p = p.merge(geo, on=["period", "track", "pair", "plot"], how="left", validate="one_to_one")
    if not (p.los_u_pair.notna().all() and p.los_u_pair.between(0, 1, inclusive="right").all()):
        raise ValueError("missing or non-physical recovered P6 pair look geometry")

    acq = pd.read_csv(cube / "gold/plots_acq.csv.gz", usecols=["track", "plot", "time_utc"])
    acq = acq[acq["plot"] == "P6"].copy()
    acq["date"] = pd.to_datetime(acq["time_utc"], utc=True).dt.tz_convert(None).values.astype("datetime64[D]")
    cons = pd.Series(False, index=p.index)
    t1_d = p.t1.dt.tz_convert(None).values.astype("datetime64[D]")
    t2_d = p.t2.dt.tz_convert(None).values.astype("datetime64[D]")
    for track in ("ascending", "descending"):
        dates = np.sort(acq.loc[acq.track == track, "date"].unique())
        mask = (p.track == track).to_numpy(bool)
        cons.loc[mask] = np.searchsorted(dates, t2_d[mask]) - np.searchsorted(dates, t1_d[mask], side="right") == 0
    p["is_consecutive_acq"] = cons.to_numpy(bool)

    pair_flags = []
    for track, g in p.groupby("track"):
        aud = scoring.audit_pairs(
            g.assign(dummy=0.0),
            truth.laser_surface_cm * 10.0,
            boolean_flags(truth.laser_ok),
            protocol,
            ["dummy"],
            excluded_intervals=intervals,
        )
        pair_flags.append(
            aud[
                [
                    "track",
                    "pair",
                    "truth_t1_mm",
                    "truth_t2_mm",
                    "truth_inc_mm",
                    "truth_missing",
                    "truth_qc_invalid",
                    "excluded_interval",
                    "truth_eligible",
                ]
            ]
        )
    p = p.merge(pd.concat(pair_flags, ignore_index=True), on=["track", "pair"], validate="one_to_one")

    state_ok = np.ones(len(p), dtype=bool)
    for root in ("flag_frozen_air", "flag_snow_om", "flag_snow_imgw"):
        for side in ("t1", "t2"):
            state_ok &= ~boolean_flags(p[f"{root}_{side}"]).fillna(True).to_numpy(bool)
    wet1 = boolean_flags(p.flag_wet_any_t1)
    wet2 = boolean_flags(p.flag_wet_any_t2)
    state_ok &= wet1.notna().to_numpy() & wet2.notna().to_numpy()
    plat_ok = p.platforms.str.fullmatch(r"S1[ABC]/S1[ABC]", na=False).to_numpy(bool)
    p["platform_valid"] = plat_ok
    p["state_valid"] = state_ok & plat_ok

    laser_snow = (
        boolean_flags(p.laser_snow_t1).fillna(True).to_numpy(bool)
        | boolean_flags(p.laser_snow_t2).fillna(True).to_numpy(bool)
    )
    p["detect_state_valid"] = p.state_valid & ~laser_snow
    p["wet"] = wet1.fillna(False).to_numpy(bool) | wet2.fillna(False).to_numpy(bool)
    p["wet_ends"] = wet1.fillna(False).astype(int).to_numpy() + wet2.fillna(False).astype(int).to_numpy()
    mid = p.t1 + (p.t2 - p.t1) / 2
    p["is_summer"] = mid.dt.month.isin([6, 7, 8]).astype(int).to_numpy()
    p["is_desc"] = (p.track == "descending").astype(int).to_numpy()
    p["abs_d_vh_db"] = pd.to_numeric(p.d_vh_db_3x3, errors="coerce").abs().to_numpy(float)

    p["y_los_mm"] = -(p.unw_1x1 - p.ref_hard_unw) * WAVELENGTH_MM / (4.0 * np.pi)
    p["y_vert_mm"] = p.y_los_mm / p.los_u_pair
    p["radar_valid"] = (
        np.isfinite(p.y_vert_mm.to_numpy(float))
        & np.isfinite(p.coh_3x3.to_numpy(float))
        & (p.coh_3x3.to_numpy(float) > 0)
    )
    p["conncomp_positive"] = (pd.to_numeric(p.conncomp_1x1, errors="coerce").fillna(0) > 0).to_numpy(bool)
    p["detect_train_eligible"] = p.truth_eligible & p.detect_state_valid & p.radar_valid
    p["year"] = p.t1.dt.year.to_numpy(int)
    p["same_year"] = (p.t1.dt.year == p.t2.dt.year).to_numpy(bool)
    p = p.sort_values(["track", "t1", "t2"]).reset_index(drop=True)
    p["pair_row_id"] = np.arange(len(p), dtype=int)
    return p


def run_regime_year(
    all_pairs: pd.DataFrame,
    year: int,
    fold_info: dict,
    noise_year: dict,
    *,
    regime: str,
    require_conncomp: bool = False,
    miss_scale_mm: float = WAVELENGTH_MM / 4.0,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Predict all 8 candidates for one test year and regime without using test-year targets."""
    if regime == "consecutive_6_12d":
        sub = all_pairs[
            all_pairs.same_year
            & (all_pairs.year == year)
            & all_pairs.is_consecutive_acq
            & all_pairs.revisit_days.isin([6, 12])
        ].copy()
    else:
        target_rev = 6 if year in (2021, 2025) else 12
        sub = all_pairs[
            all_pairs.same_year & (all_pairs.year == year) & (all_pairs.revisit_days == target_rev)
        ].copy()
    sub = sub.sort_values(["track", "t1", "t2"]).copy()
    orig_idx = sub.index
    sub = sub.reset_index(drop=True)

    obs_usable = sub.state_valid.to_numpy(bool) & sub.radar_valid.to_numpy(bool)
    if require_conncomp:
        obs_usable &= sub.conncomp_positive.to_numpy(bool)
    sub["obs_usable"] = obs_usable
    sub["truth_eligible_regime"] = sub.truth_eligible.to_numpy(bool) & obs_usable

    # CRB noise per pair from fold-calibrated stable-ground parameters
    sigma_noise_los = np.full(len(sub), np.nan, dtype=float)
    for k, row in enumerate(sub.itertuples()):
        rv = 6 if int(row.revisit_days) <= 7 else 12
        par = noise_year[rv][str(bool(row.wet))]
        sigma_noise_los[k] = float(f3.crb_sigma_mm(row.coh_3x3, par["looks"], par["floor_mm"]))
    sub["sigma_noise_los_mm"] = sigma_noise_los
    sub["sigma_noise_vert_mm"] = sigma_noise_los / sub.los_u_pair.to_numpy(float)

    # Detectability probabilities mapped from the fold models by original pair index
    for key in ("p_detect_hydro", "p_detect_no_hydro", "p_detect_weather"):
        sub[key] = fold_info[key].reindex(orig_idx).to_numpy(float)

    sub["sigma_v3_vert_mm"] = (
        f3.detect_inflated_sigma(sigma_noise_los, sub.p_detect_hydro.to_numpy(float), miss_scale_mm=miss_scale_mm)
        / sub.los_u_pair.to_numpy(float)
    )
    sub["sigma_no_hydro_vert_mm"] = (
        f3.detect_inflated_sigma(sigma_noise_los, sub.p_detect_no_hydro.to_numpy(float), miss_scale_mm=miss_scale_mm)
        / sub.los_u_pair.to_numpy(float)
    )
    sub["sigma_weather_vert_mm"] = (
        f3.detect_inflated_sigma(sigma_noise_los, sub.p_detect_weather.to_numpy(float), miss_scale_mm=miss_scale_mm)
        / sub.los_u_pair.to_numpy(float)
    )

    surf = fold_info["surface"]
    zero_ou = fold_info["zero_hydro_ou"]
    w_logger = fold_info["driver_logger"]
    w_sim = fold_info["driver_sim"]

    # 1. Single-track chain increment on each pair
    sub["chain"] = np.where(obs_usable, sub.y_vert_mm.to_numpy(float), np.nan)
    # 2. Hydrological priors alone
    sub["hydro_prior"] = driver_pair_increments(sub.t1, sub.t2, w_logger, surf["g_mm_per_cm"])
    sub["hydro_weather_only"] = driver_pair_increments(sub.t1, sub.t2, w_sim, surf["g_mm_per_cm"])

    # 3-7. Smoother candidates
    smoother_specs = [
        ("v3_point_smoother", w_logger, surf["g_mm_per_cm"], surf["tau_days"], surf["sigma_r_mm"], "sigma_v3_vert_mm"),
        ("dual_track_no_hydro", w_logger, 0.0, zero_ou["tau_days"], zero_ou["sigma_r_mm"], "sigma_no_hydro_vert_mm"),
        (
            "dual_track_no_hydro_same_weights",
            w_logger,
            0.0,
            zero_ou["tau_days"],
            zero_ou["sigma_r_mm"],
            "sigma_v3_vert_mm",
        ),
        ("v3_no_detect", w_logger, surf["g_mm_per_cm"], surf["tau_days"], surf["sigma_r_mm"], "sigma_noise_vert_mm"),
        ("v3_weather_only", w_sim, surf["g_mm_per_cm"], surf["tau_days"], surf["sigma_r_mm"], "sigma_weather_vert_mm"),
    ]
    node_frames = []
    for name, w_ser, g_val, tau_val, sig_r_val, sig_col in smoother_specs:
        nodes_df, pair_out = smooth_point_increments(
            sub.assign(sigma_vert_mm=sub[sig_col]),
            w_ser,
            g_val,
            tau_val,
            sig_r_val,
        )
        sub[name] = pair_out["increment_mm"]
        sub[f"{name}_sd_mm"] = pair_out["increment_sd_mm"]
        nodes_df.insert(0, "regime", regime)
        nodes_df.insert(1, "year", int(year))
        nodes_df.insert(2, "candidate", name)
        node_frames.append(nodes_df)

    sub["regime"] = regime
    return sub, pd.concat(node_frames, ignore_index=True)


def compute_posterior_coverage(
    pair_df: pd.DataFrame,
    node_df: pd.DataFrame,
    truth: pd.DataFrame,
    protocol,
    intervals: list[tuple],
) -> pd.DataFrame:
    """Empirical 1-SD and 2-SD coverage for pair increments and demeaned connected segments."""
    rows = []
    for (regime, year, track), g in pair_df.groupby(["regime", "year", "track"], sort=True):
        elig = g[g.truth_eligible_regime].copy()
        for cand in SMOOTHER_CANDIDATES:
            sd_col = f"{cand}_sd_mm"
            ok = np.isfinite(elig[cand].to_numpy(float)) & np.isfinite(elig[sd_col].to_numpy(float)) & (elig[sd_col] > 0)
            sub = elig[ok]
            if len(sub):
                z = (sub[cand].to_numpy(float) - sub.truth_inc_mm.to_numpy(float)) / sub[sd_col].to_numpy(float)
                rows.append(
                    {
                        "regime": regime,
                        "year": int(year),
                        "track": track,
                        "candidate": cand,
                        "quantity": "pair_increment",
                        "n": int(len(sub)),
                        "within_1sd": float(np.mean(np.abs(z) <= 1.0)),
                        "within_2sd": float(np.mean(np.abs(z) <= 2.0)),
                        "mean_sd_mm": float(np.mean(sub[sd_col])),
                        "median_sd_mm": float(np.median(sub[sd_col])),
                    }
                )

    # Node-level demeaned segment coverage per (regime, year, candidate)
    valid_truth = boolean_flags(truth.laser_ok).fillna(False).to_numpy(bool)
    laser_mm = (truth.laser_surface_cm * 10.0).where(valid_truth)
    for (regime, year, cand), ng in node_df.groupby(["regime", "year", "candidate"], sort=True):
        ng = ng.sort_values("time_utc").copy()
        idx = pd.DatetimeIndex(pd.to_datetime(ng.time_utc, utc=True))
        ng["truth_mm"] = laser_mm.reindex(idx, method="nearest", tolerance="31min").to_numpy(float)
        ng["quality"] = (
            boolean_flags(truth.laser_ok)
            .reindex(idx, method="nearest", tolerance="31min")
            .fillna(False)
            .to_numpy(bool)
        )
        blocked = scoring._interval_mask(ng.time_utc, ng.time_utc, [*protocol.datum_breaks, *intervals])
        ng["valid_node"] = np.isfinite(ng.truth_mm) & ng.quality & ~blocked
        ng["datum"] = protocol.datum(ng.time_utc)
        sub = ng[ng.valid_node].copy()
        if len(sub) < 4:
            continue
        gap = sub.time_utc.diff().dt.total_seconds().div(86400.0).gt(15.0).fillna(True) | (
            sub.datum != sub.datum.shift()
        )
        sub["seg"] = gap.cumsum().to_numpy(int)
        sub = sub[sub.groupby("seg").seg.transform("size") >= 4].copy()
        if len(sub) < 4:
            continue
        dev = (sub.h_mm - sub.groupby("seg").h_mm.transform("mean")) - (
            sub.truth_mm - sub.groupby("seg").truth_mm.transform("mean")
        )
        z = dev.to_numpy(float) / sub.h_sd_mm.to_numpy(float)
        rows.append(
            {
                "regime": regime,
                "year": int(year),
                "track": "dual_track_nodes",
                "candidate": cand,
                "quantity": "demeaned_segment_level",
                "n": int(len(sub)),
                "within_1sd": float(np.mean(np.abs(z) <= 1.0)),
                "within_2sd": float(np.mean(np.abs(z) <= 2.0)),
                "mean_sd_mm": float(np.mean(sub.h_sd_mm)),
                "median_sd_mm": float(np.median(sub.h_sd_mm)),
            }
        )
    return pd.DataFrame(rows)


def build_winter_and_estimand_reconciliation(
    hub: Path,
    protocol,
    level_winters: pd.DataFrame,
    primary_summary: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Reconcile historical v3/v4/X-135 outputs and winter steps against X-150."""
    v4_w = pd.read_csv(hub / "08_deliverables/insar_full_test/v4_head_to_head/winters.csv")
    x135_w = pd.read_csv(hub / "08_deliverables/insar_full_test/nested_winter_x135/nested_steps.csv")
    v4_w["from_dt"] = pd.to_datetime(v4_w["from"], utc=True)
    v4_w["to_dt"] = pd.to_datetime(v4_w["to"], utc=True)
    d_from = protocol.datum(v4_w.from_dt)
    d_to = protocol.datum(v4_w.to_dt)
    v4_w["current_protocol_same_datum"] = np.asarray(d_from == d_to, dtype=bool)
    v4_w["current_protocol_datum_note"] = np.where(
        v4_w.current_protocol_same_datum,
        "within single laser datum",
        "crosses 2024-04-08..2024-04-16 sensor step break in current protocol.yaml",
    )

    winter_rows = []
    for r in v4_w.itertuples(index=False):
        winter_rows.append(
            {
                "source": "historical_v4_x119",
                "winter": r.winter,
                "track": r.track,
                "estimate": r.estimate,
                "from": str(r.from_dt),
                "to": str(r.to_dt),
                "scorable_under_current_datum_rule": bool(r.current_protocol_same_datum),
                "datum_status": r.current_protocol_datum_note,
                "historical_truth_change_mm": float(r.laser_change_mm),
                "historical_estimate_change_mm": float(r.insar_change_mm),
                "historical_difference_mm": float(r.difference_mm),
            }
        )
    for _, r in x135_w[x135_w.role == "nested choice"].iterrows():
        winter_rows.append(
            {
                "source": "historical_nested_x135",
                "winter": r["outer_winter"],
                "track": r["track"],
                "estimate": f"nested_choice ({r['estimate']})",
                "from": str(r["from"]),
                "to": str(r["to"]),
                "scorable_under_current_datum_rule": r["outer_winter"] != "2023/24",
                "datum_status": (
                    "crosses April 2024 break in current protocol; X-147 audited break adjustment"
                    if r["outer_winter"] == "2023/24"
                    else "within single laser datum"
                ),
                "historical_truth_change_mm": float(r["laser_change_mm"]),
                "historical_estimate_change_mm": float(r["insar_change_mm"]),
                "historical_difference_mm": float(r["difference_mm"]),
            }
        )
    if not level_winters.empty:
        for _, r in level_winters.iterrows():
            winter_rows.append(
                {
                    "source": "publication_x150_datum_safe",
                    "winter": r["winter"],
                    "track": r["track"],
                    "estimate": r["estimate"],
                    "from": str(r["from"]),
                    "to": str(r["to"]),
                    "scorable_under_current_datum_rule": bool(r["scorable"]),
                    "datum_status": r["reason"],
                    "historical_truth_change_mm": (
                        float(r["truth_change_mm"]) if np.isfinite(r["truth_change_mm"]) else np.nan
                    ),
                    "historical_estimate_change_mm": (
                        float(r["estimate_change_mm"]) if np.isfinite(r["estimate_change_mm"]) else np.nan
                    ),
                    "historical_difference_mm": (
                        float(r["difference_mm"]) if np.isfinite(r["difference_mm"]) else np.nan
                    ),
                }
            )

    v3_hist = pd.read_csv(hub / "08_deliverables/fusion_v3/wp5/validation_p6_laser.csv")
    v4_sum = pd.read_csv(hub / "08_deliverables/insar_full_test/v4_head_to_head/summary.csv")
    reconcile = []
    for r in v3_hist[v3_hist.estimate.isin(["h_v3_mm", "chain_asc_mm", "chain_des_mm", "prior_mm"])].itertuples():
        reconcile.append(
            {
                "experiment": "X-078 (original v3 WP5)",
                "candidate": r.estimate,
                "variant": r.variant if isinstance(r.variant, str) else "",
                "period_or_year": str(r.year),
                "track": "dual_track_nodes" if r.estimate in ("h_v3_mm", "prior_mm") else r.estimate.split("_")[1],
                "support_count": int(r.n_dates),
                "estimand": "within-segment demeaned level RMSE (mm), unmatched date counts",
                "fold_boundary": "g/OU/detectability exclude test year; bucket fixed 2020-2023; WP0 noise pooled; global g in detector feature",
                "metric_value_mm": float(r.rmse_mm),
            }
        )
    for r in v4_sum.itertuples():
        reconcile.append(
            {
                "experiment": "X-119 (v4 head-to-head)",
                "candidate": r.estimate,
                "variant": "consecutive 6/12d",
                "period_or_year": "2021-2025 median season",
                "track": r.track,
                "support_count": int(r.winter_steps),
                "estimand": "median detrended seasonal level RMSE (mm); winter MAE in separate column",
                "fold_boundary": "season excludes year; winter excludes 2 years; reuses W5.inputs global g feature and pooled WP0 noise",
                "metric_value_mm": float(r.season_rmse_median_mm),
            }
        )
    for r in primary_summary[
        (primary_summary.comparator == "chain") & (primary_summary.block_days == 28)
    ].itertuples():
        reconcile.append(
            {
                "experiment": "X-150 (fold-clean matched support)",
                "candidate": r.candidate,
                "variant": "primary_2021_2025 equal_year_mse",
                "period_or_year": "2021,2025",
                "track": r.track,
                "support_count": int(r.common_pairs),
                "estimand": "common-pair vertical increment RMSE (mm), datum-safe, outer-year excluded for all fits",
                "fold_boundary": "strict outer-year exclusion for bucket, floor, init, g, OU, CRB noise and detector feature/scaler/model",
                "metric_value_mm": float(r.rmse_candidate_mm),
            }
        )
    return pd.DataFrame(winter_rows), pd.DataFrame(reconcile)


def write_outputs_and_report(
    out: Path,
    pair_df: pd.DataFrame,
    comparisons: pd.DataFrame,
    inc_df: pd.DataFrame,
    lev_df: pd.DataFrame,
    cov_df: pd.DataFrame,
    winter_df: pd.DataFrame,
    reconcile_df: pd.DataFrame,
    verdict: dict,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)
    prim = comparisons[
        (comparisons.regime == "fixed_revisit")
        & (comparisons.comparison == "primary_2021_2025")
        & (comparisons.block_days == 28)
        & (comparisons.comparator == "chain")
        & (comparisons.candidate.isin(["v3_point_smoother", "dual_track_no_hydro", "v3_no_detect", "v3_weather_only", "hydro_prior"]))
    ]
    order = ["v3_point_smoother", "dual_track_no_hydro", "v3_no_detect", "v3_weather_only", "hydro_prior"]
    labels = {
        "v3_point_smoother": "v3 smoother\n(logger + dual-track)",
        "dual_track_no_hydro": "Dual-track\nno-hydro (g=0)",
        "v3_no_detect": "v3 smoother\nno detectability",
        "v3_weather_only": "v3 smoother\nweather bucket only",
        "hydro_prior": "Hydrological\nprior only (g·W)",
    }
    y_pos = np.arange(len(order))
    offsets = {"ascending": -0.15, "descending": 0.15}
    colors = {"ascending": "#1b6ca8", "descending": "#d95f02"}
    axes[0].axvline(0.0, color="#444", lw=1.0, ls="--")
    for track in ("ascending", "descending"):
        sub = prim[prim.track == track].set_index("candidate").reindex(order)
        x = sub.gain_mm.to_numpy(float)
        lo = sub.ci_low.to_numpy(float)
        hi = sub.ci_high.to_numpy(float)
        yy = y_pos + offsets[track]
        axes[0].plot(x, yy, "o", color=colors[track], label=track)
        axes[0].hlines(yy, lo, hi, color=colors[track], lw=2.0)
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([labels[k] for k in order])
    axes[0].set_xlabel("RMSE gain vs single-track chain (mm; positive = better than chain)")
    axes[0].set_title("Primary 6-day (2021 & 2025 balanced): gain vs chain")
    axes[0].legend(loc="lower left")

    yr_sub = inc_df[
        (inc_df.regime == "fixed_revisit")
        & (inc_df.support == "common")
        & (inc_df.scope.str.startswith("year_"))
        & (inc_df.estimate.isin(["chain", "v3_point_smoother", "dual_track_no_hydro", "hydro_prior"]))
    ].copy()
    yr_sub["year_num"] = yr_sub.scope.str.removeprefix("year_").astype(int)
    style_map = {
        ("chain", "ascending"): ("o-", "#1b6ca8", "Chain (asc)"),
        ("v3_point_smoother", "ascending"): ("s--", "#0b3c5d", "v3 smoother (asc)"),
        ("chain", "descending"): ("o-", "#d95f02", "Chain (desc)"),
        ("v3_point_smoother", "descending"): ("s--", "#8c2d04", "v3 smoother (desc)"),
    }
    for (est, trk), (mk, col, lab) in style_map.items():
        g = yr_sub[(yr_sub.estimate == est) & (yr_sub.track == trk)].sort_values("year_num")
        if len(g):
            axes[1].plot(g.year_num, g.rmse_increments_mm, mk, color=col, label=lab)
    axes[1].set_xticks( list(YEARS) )
    axes[1].set_xlabel("Test year (outer-year fold)")
    axes[1].set_ylabel("Common-pair vertical increment RMSE (mm)")
    axes[1].set_title("Per-year increment RMSE on matched P6 pairs")
    axes[1].legend(fontsize=8)
    fig.savefig(out / "temporal_fusion.png", dpi=180)
    plt.close(fig)

    readme = f"""# X-150 — temporal fusion and baselines on matched P6 support

Generated from the committed prospective specification (`X-150.yaml`) and fold-clean implementation.

**Primary interpretation:** {verdict['interpretation']}

All comparisons use identical valid P6 laser pairs per track via `publication_scoring.py`, with recovered pair-specific look geometry and strict outer-year training exclusions for the water bucket, floor and initialisation, surface response `g`, OU residual parameters, stable-ground CRB noise calibration and detectability features/scaler/classifier.

![Temporal fusion comparison](temporal_fusion.png)

Files in this directory:
- `paired_comparisons.csv`: primary, secondary, per-year and sensitivity paired block-bootstrap RMSE comparisons.
- `increment_metrics.csv`: native and common support RMSE, MAE, bias, correlation and amplitude slope.
- `level_metrics.csv`: connected-span and seasonal physical level RMSE, net-change error and detrended shape metrics.
- `posterior_coverage.csv`: 1-SD and 2-SD empirical coverage and posterior SD width on increments and demeaned segments.
- `winter_audit.csv` and `estimand_reconciliation.csv`: reconciliation with historical `X-078`, `X-119` and `X-135`.
- `pair_predictions.csv.gz`, `node_series.csv.gz`, `fold_parameters.json`, `bootstrap_draws.csv.gz` and `run_manifest.json`.
"""
    (out / "README.md").write_text(readme)

    def html_table(df: pd.DataFrame) -> str:
        if df.empty:
            return "<p>No rows.</p>"
        return df.to_html(index=False, float_format=lambda v: f"{v:.4g}", border=0, escape=True)

    img_b64 = base64.b64encode((out / "temporal_fusion.png").read_bytes()).decode()
    main_comp = comparisons[
        (comparisons.regime == "fixed_revisit")
        & (comparisons.comparison.isin(["primary_2021_2025", "secondary_2022_2024"]))
        & (comparisons.comparator.isin(["chain", "hydro_prior", "v3_point_smoother"]))
    ]
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8"><title>X-150 temporal fusion review</title>
<style>body{{font:16px/1.6 system-ui;margin:2rem auto;max-width:1280px;padding:0 1rem;color:#172d35}}
table{{border-collapse:collapse;font-size:13px;white-space:nowrap}}td,th{{padding:6px 9px;border-bottom:1px solid #ddd}}
.scroll{{overflow:auto;border:1px solid #ddd;margin:1rem 0}}img{{width:100%}}h1,h2{{line-height:1.2}}</style>
<h1>X-150: temporal fusion and baselines on matched P6 support</h1>
<p><b>{html.escape(verdict['interpretation'])}</b></p>
<img alt="Temporal fusion comparison" src="data:image/png;base64,{img_b64}">
<h2>Primary and secondary paired RMSE comparisons</h2><div class="scroll">{html_table(main_comp)}</div>
<h2>Increment accuracy and amplitude slopes (common &amp; native support)</h2><div class="scroll">{html_table(inc_df[inc_df.regime == 'fixed_revisit'])}</div>
<h2>Connected-span and seasonal level errors (physical vs detrended)</h2><div class="scroll">{html_table(lev_df[lev_df.regime == 'fixed_revisit'])}</div>
<h2>Posterior uncertainty coverage and width</h2><div class="scroll">{html_table(cov_df[cov_df.regime == 'fixed_revisit'])}</div>
<h2>Winter step audit and historical estimand reconciliation</h2>
<div class="scroll">{html_table(reconcile_df)}</div>
<div class="scroll">{html_table(winter_df)}</div>
</html>"""
    (out / "Review.html").write_text(page)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--attempt", default="run03")
    args = parser.parse_args()
    if not args.attempt.isalnum():
        raise ValueError("attempt must be alphanumeric")
    hub = require_private_hub()
    base = hub / "08_deliverables/publication_tests"
    prereg = base / "preregistration/X-150.yaml"
    out = base / "X-150" / args.attempt
    if out.exists():
        raise FileExistsError("retain existing attempt; use a new attempt ID and document the reason")

    manifest = guard(hub, prereg)
    out.mkdir(parents=True)
    (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("C-081 input hashes and committed X-150 code verified; preparing daily and P6 inputs.", flush=True)

    protocol = scoring.load_protocol(hub / "08_deliverables/insar_full_test/protocol.yaml")
    fills = pd.read_csv(hub / "08_deliverables/field_p6/laser_qc/interpolated.csv")
    intervals = list(zip(fills.start, fills.end))
    daily, truth = daily_inputs(hub, protocol, intervals)
    support = {year: surface_training_support(daily, year) for year in YEARS}
    for year, count in support.items():
        if count["safe_changes"] < 30 or count["ou_days"] < 60:
            raise ValueError(f"insufficient surface training support for {year}: {count}")

    noise_by_year = calibrate_stable_noise(hub)
    p6_pairs = load_p6_pairs(hub, truth, protocol, intervals)

    folds_meta: dict[str, dict] = {}
    fold_runtime: dict[int, dict] = {}
    for year in YEARS:
        surf = fit_surface_prior(daily, year)
        zero_ou = fit_zero_hydro_ou(daily, year)
        w_logger, w_sim, water_par = fit_water_driver(daily, year)
        p_hydro, _, det_hydro = fit_detectability_model(
            p6_pairs, w_logger, surf["g_mm_per_cm"], year, include_driver=True
        )
        p_no_hydro, _, det_no_hydro = fit_detectability_model(
            p6_pairs, w_logger, 0.0, year, include_driver=False
        )
        p_weather, _, det_weather = fit_detectability_model(
            p6_pairs, w_sim, surf["g_mm_per_cm"], year, include_driver=True
        )
        folds_meta[str(year)] = {
            "surface": surf,
            "zero_hydro_ou": zero_ou,
            "water": water_par,
            "noise": noise_by_year[year],
            "detect_hydro": det_hydro,
            "detect_no_hydro": det_no_hydro,
            "detect_weather": det_weather,
        }
        fold_runtime[year] = {
            "surface": surf,
            "zero_hydro_ou": zero_ou,
            "driver_logger": w_logger,
            "driver_sim": w_sim,
            "p_detect_hydro": pd.Series(p_hydro, index=p6_pairs.index),
            "p_detect_no_hydro": pd.Series(p_no_hydro, index=p6_pairs.index),
            "p_detect_weather": pd.Series(p_weather, index=p6_pairs.index),
        }
    (out / "fold_parameters.json").write_text(json.dumps(folds_meta, indent=2) + "\n")

    regimes = [
        ("fixed_revisit", False, WAVELENGTH_MM / 4.0),
        ("conncomp_positive", True, WAVELENGTH_MM / 4.0),
        ("miss_scale_half_wave", False, WAVELENGTH_MM / 2.0),
        ("consecutive_6_12d", False, WAVELENGTH_MM / 4.0),
    ]
    pair_parts, node_parts = [], []
    for reg_name, req_cc, miss_scale in regimes:
        for year in YEARS:
            sub_p, sub_n = run_regime_year(
                p6_pairs,
                year,
                fold_runtime[year],
                noise_by_year[year],
                regime=reg_name,
                require_conncomp=req_cc,
                miss_scale_mm=miss_scale,
            )
            pair_parts.append(sub_p)
            node_parts.append(sub_n)
        print(f"Completed smoother predictions for regime: {reg_name}", flush=True)

    all_pred = pd.concat(pair_parts, ignore_index=True)
    all_nodes = pd.concat(node_parts, ignore_index=True)

    # Evaluate paired block-bootstrap intervals across primary, secondary and per-year scopes
    comp_rows, draw_rows = [], []
    comparators = ["chain", "hydro_prior", "v3_point_smoother"]
    for reg_name, _, _ in regimes:
        reg_df = all_pred[all_pred.regime == reg_name].copy()
        reg_df["truth_eligible"] = reg_df.truth_eligible_regime
        scopes = [
            ("primary_2021_2025", [2021, 2025], False, 20),
            ("primary_2021_2025_pooled", [2021, 2025], True, 20),
            ("secondary_2022_2024", [2022, 2023, 2024], True, 20),
            ("secondary_2022_2024_equal_year", [2022, 2023, 2024], False, 20),
            *((f"year_{y}", [y], False, 20) for y in YEARS),
        ]
        for scope_name, yrs, pool_flag, min_p in scopes:
            days_list = (28, 56) if reg_name == "fixed_revisit" else (28,)
            for days in days_list:
                res, drw = paired_temporal_intervals(
                    reg_df,
                    yrs,
                    CANDIDATES,
                    comparators,
                    days=days,
                    min_pairs=min_p,
                    pool_years=pool_flag,
                )
                if not res.empty:
                    comp_rows.append(res.assign(regime=reg_name, comparison=scope_name))
                if not drw.empty and reg_name == "fixed_revisit" and scope_name in ("primary_2021_2025", "secondary_2022_2024"):
                    draw_rows.append(drw.assign(regime=reg_name, comparison=scope_name))

    comparisons = pd.concat(comp_rows, ignore_index=True)

    # Evaluate native and common support increment & level metrics via publication_scoring.score
    inc_rows, lev_rows, win_rows = [], [], []
    truth_mm = truth.laser_surface_cm * 10.0
    truth_qc = boolean_flags(truth.laser_ok)
    for reg_name, _, _ in regimes:
        reg_df = all_pred[all_pred.regime == reg_name].copy()
        # Mask unavailable/unusable radar observations as NaN so publication_scoring sees true native availability
        for col in CANDIDATES:
            reg_df[col] = np.where(reg_df.obs_usable, reg_df[col].to_numpy(float), np.nan)
        score_scopes = [
            ("all_2021_2025", list(YEARS)),
            ("primary_2021_2025", [2021, 2025]),
            ("secondary_2022_2024", [2022, 2023, 2024]),
            *((f"year_{y}", [y]) for y in YEARS),
        ]
        for scope_name, yrs in score_scopes:
            sub_scope = reg_df[reg_df.year.isin(yrs)]
            for track, tg in sub_scope.groupby("track", sort=True):
                tg_clean = tg.drop(columns=["track"]).sort_values("t1").reset_index(drop=True)
                scored = scoring.score(
                    tg_clean,
                    truth_mm,
                    truth_qc,
                    protocol,
                    CANDIDATES,
                    excluded_intervals=intervals,
                )
                if not scored["increments"].empty:
                    inc_rows.append(scored["increments"].assign(regime=reg_name, scope=scope_name, track=track))
                if not scored["levels"].empty and scope_name in ("all_2021_2025", "primary_2021_2025", "secondary_2022_2024"):
                    lev_rows.append(scored["levels"].assign(regime=reg_name, scope=scope_name, track=track))
                if not scored["winters"].empty and scope_name == "all_2021_2025" and reg_name in ("fixed_revisit", "consecutive_6_12d"):
                    win_rows.append(scored["winters"].assign(regime=reg_name, track=track))

    inc_df = pd.concat(inc_rows, ignore_index=True)
    lev_df = pd.concat(lev_rows, ignore_index=True) if lev_rows else pd.DataFrame()
    win_native_df = pd.concat(win_rows, ignore_index=True) if win_rows else pd.DataFrame()
    cov_df = compute_posterior_coverage(all_pred, all_nodes, truth, protocol, intervals)

    primary_rows = comparisons[
        (comparisons.regime == "fixed_revisit")
        & (comparisons.comparison == "primary_2021_2025")
        & (comparisons.block_days == 28)
    ]
    winter_df, reconcile_df = build_winter_and_estimand_reconciliation(
        hub, protocol, win_native_df, primary_rows
    )

    v3_vs_chain = primary_rows[
        (primary_rows.comparator == "chain") & (primary_rows.candidate == "v3_point_smoother")
    ]
    v3_vs_hydro = primary_rows[
        (primary_rows.comparator == "hydro_prior") & (primary_rows.candidate == "v3_point_smoother")
    ]
    chain_tracks = v3_vs_chain.loc[v3_vs_chain.material_gain.eq(True), "track"].tolist()
    hydro_tracks = v3_vs_hydro.loc[v3_vs_hydro.material_gain.eq(True), "track"].tolist()
    both_tracks = sorted(set(chain_tracks) & set(hydro_tracks))
    if len(both_tracks) == 2:
        interp = "Material primary increment RMSE benefit over both chain and hydrological prior on both tracks."
    elif len(both_tracks) == 1:
        interp = (
            f"Conditional track-specific primary benefit: v3_point_smoother materially improves over both chain and "
            f"hydrological prior on {both_tracks[0]} only ({', '.join(f'{r.track}: gain vs chain {r.gain_mm:+.3f} mm [{r.ci_low:+.3f}, {r.ci_high:+.3f}]' for r in v3_vs_chain.itertuples())})."
        )
    else:
        details = ", ".join(
            f"{r.track}: chain {r.rmse_comparator_mm:.3f} mm vs smoother {r.rmse_candidate_mm:.3f} mm "
            f"(gain {r.gain_mm:+.3f} mm, 95% CI [{r.ci_low:+.3f}, {r.ci_high:+.3f}])"
            for r in v3_vs_chain.itertuples()
        )
        interp = (
            f"Mixed / conditional primary outcome: v3_point_smoother beats hydro_prior on {', '.join(hydro_tracks) or 'neither track'}, "
            f"while against the single-track chain ({details}) the 10% material-gain rule is met on {', '.join(chain_tracks) or 'neither track'}."
        )

    verdict = {
        "interpretation": interp,
        "material_gain_vs_chain_tracks": chain_tracks,
        "material_gain_vs_hydro_tracks": hydro_tracks,
        "material_gain_vs_both_tracks": both_tracks,
        "primary_v3_vs_chain": json.loads(v3_vs_chain.to_json(orient="records")),
        "primary_v3_vs_hydro": json.loads(v3_vs_hydro.to_json(orient="records")),
        "scope_note": "Point P6 temporal reconstruction with contemporary dual-track radar and allowed water forcing; not forecasting and not winter-tie validation.",
    }

    all_pred.to_csv(out / "pair_predictions.csv.gz", index=False)
    all_nodes.to_csv(out / "node_series.csv.gz", index=False)
    comparisons.to_csv(out / "paired_comparisons.csv", index=False)
    inc_df.to_csv(out / "increment_metrics.csv", index=False)
    lev_df.to_csv(out / "level_metrics.csv", index=False)
    cov_df.to_csv(out / "posterior_coverage.csv", index=False)
    winter_df.to_csv(out / "winter_audit.csv", index=False)
    reconcile_df.to_csv(out / "estimand_reconciliation.csv", index=False)
    if draw_rows:
        pd.concat(draw_rows, ignore_index=True).to_csv(out / "bootstrap_draws.csv.gz", index=False)
    (out / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")

    write_outputs_and_report(
        out, all_pred, comparisons, inc_df, lev_df, cov_df, winter_df, reconcile_df, verdict
    )

    manifest["completed_utc"] = datetime.now(timezone.utc).isoformat()
    manifest["outputs"] = [
        {"path": f.name, "bytes": f.stat().st_size, "sha256": digest(f)}
        for f in sorted(out.iterdir())
        if f.is_file() and f.name != "run_manifest.json"
    ]
    (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(interp, flush=True)


if __name__ == "__main__":
    main()
