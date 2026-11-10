"""X-149: validate and package frozen inputs on the Mac; no model fitting."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import rioxarray
import xarray as xr
import yaml
from pyproj import Transformer

from insar_wetlands import publication_scoring as scoring
from insar_wetlands.fusion import hamon_pet
from insar_wetlands.paths import require_private_hub
from insar_wetlands.placement import HYP3_CONTENT_SHIFT_M
from insar_wetlands.publication_prior import surface_training_support
from insar_wetlands.scoring import assert_preregistered
from insar_wetlands.transect_response import boolean_flags

REPO = Path(__file__).resolve().parents[1]


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2 ** 20), b""):
            h.update(block)
    return h.hexdigest()


def committed_identity(paths):
    cmd = ["git", "-C", str(REPO)]
    dirty = subprocess.run([*cmd, "status", "--porcelain", "--", *paths],
                           check=True, text=True, capture_output=True).stdout.strip()
    if dirty:
        raise RuntimeError("commit preparation/implementation before execution")
    for p in paths:
        subprocess.run([*cmd, "ls-files", "--error-unmatch", p], check=True, capture_output=True)
    committed = yaml.safe_load(subprocess.run([*cmd, "show", "HEAD:config/register.yaml"],
                                              check=True, text=True, capture_output=True).stdout)
    current = yaml.safe_load((REPO / "config/register.yaml").read_text())
    name = "publication_spatial_prepare_x149"
    if committed["entries"].get(name) != current["entries"].get(name) or name not in committed["entries"]:
        raise RuntimeError("commit the preparation entry before execution")
    return subprocess.run([*cmd, "rev-parse", "HEAD"], check=True, text=True, capture_output=True).stdout.strip()


def read_hourly(path):
    d = pd.read_csv(path, low_memory=False)
    d.index = pd.DatetimeIndex(pd.to_datetime(d.pop("time_utc"), utc=True, format="ISO8601"))
    if d.index.has_duplicates or not d.index.is_monotonic_increasing:
        raise ValueError("hourly index must be unique/increasing")
    return d


def daily_inputs(hub, protocol, intervals):
    cube = hub / "06_data/cube"
    h = read_hourly(cube / "silver/site_hourly.csv.gz")
    truth = read_hourly(cube / "gold/truth_laser_hourly.csv.gz")
    valid = boolean_flags(truth.laser_ok).fillna(False).to_numpy(bool)
    laser = (truth.laser_surface_cm * 10).where(valid)
    water = h.wtd_P6_cm.where(~boolean_flags(h.censored_P6).fillna(True).to_numpy(bool))
    idx = pd.date_range("2020-01-01", "2025-12-31", freq="D", tz="UTC", name="time")
    d = pd.DataFrame(index=idx)
    d["wtd_cm"] = water.resample("D").mean().where(water.resample("D").count() >= 12).reindex(idx)
    d["laser_mm"] = laser.resample("D").mean().where(laser.resample("D").count() >= 12).reindex(idx)
    d["rain_mm"] = h.om_era5_precipitation.resample("D").sum(min_count=20).reindex(idx)
    air = h.om_era5_land_temperature_2m
    temp = air.resample("D").mean().where(air.resample("D").count() >= 20).reindex(idx)
    plots = pd.read_csv(cube / "silver/plot_units.csv").set_index("plot")
    _, lat = Transformer.from_crs(32633, 4326, always_xy=True).transform(plots.loc["P6", "E"], plots.loc["P6", "N"])
    d["pet_mm"] = hamon_pet(temp.to_numpy(float), idx.dayofyear.to_numpy(), lat)
    # The helper may return a RangeIndex Series after pandas comparisons.
    # Daily flags are positional here; do not align integer and date indices.
    blocked = np.asarray(scoring._interval_mask(
        pd.Series(idx), pd.Series(idx + pd.Timedelta("1D") - pd.Timedelta("1ns")),
        [*protocol.datum_breaks, *intervals]), dtype=bool)
    d["laser_valid"] = d.laser_mm.notna() & ~blocked
    d.loc[~d.laser_valid, "laser_mm"] = np.nan
    d["datum"] = protocol.datum(pd.Series(idx))
    both = d.laser_valid & d.wtd_cm.notna()
    boundary = (both != both.shift()) | (d.datum != d.datum.shift()) | (idx.year != pd.Series(idx.year, index=idx).shift())
    d["segment"] = boundary.cumsum().to_numpy(int)
    return d, truth


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", choices=["v3"], default="v3")
    version = parser.parse_args().version
    hub = require_private_hub()
    base = hub / "08_deliverables/publication_tests"
    prereg = base / "preregistration/X-149_v2.yaml"
    assert_preregistered(prereg)
    source_paths = ["experiments/publication_spatial_prepare_x149.py",
                    "src/insar_wetlands/publication_scoring.py", "src/insar_wetlands/scoring.py",
                    "src/insar_wetlands/transect_response.py", "src/insar_wetlands/fusion.py",
                    "src/insar_wetlands/paths.py", "src/insar_wetlands/cube/core.py",
                    "src/insar_wetlands/publication_prior.py"]
    code = committed_identity(source_paths)
    out = base / f"X-149/inputs_{version}"
    if out.exists():
        raise FileExistsError("retain frozen preparation; use an explicit versioned amendment")
    audit_path = base / "C-081/inputs_manifest.json"
    audit = json.loads(audit_path.read_text())
    checked = []
    for record in [*audit["files"], *audit["derived_files"]]:
        # C-081 freezes observed data. Consumed preparation code is pinned to
        # this commit; unrelated editorial experiments may legitimately change.
        if record["path"].startswith(("05_code/SAr-adapted/", "scripts/")):
            continue
        p = hub / record["path"]
        if not p.is_file() or p.stat().st_size != record["bytes"] or digest(p) != record["sha256"]:
            raise RuntimeError(f"changed C-081 source: {record['path']}")
        checked.append(record)
    print("Frozen sources validated; packaging observations without fitting.", flush=True)
    protocol = scoring.load_protocol(hub / "08_deliverables/insar_full_test/protocol.yaml")
    fill = pd.read_csv(hub / "08_deliverables/field_p6/laser_qc/interpolated.csv")
    intervals = list(zip(fill.start, fill.end))
    daily, truth = daily_inputs(hub, protocol, intervals)
    support = {year: surface_training_support(daily, year) for year in (2021, 2022, 2023, 2024, 2025)}
    for year, count in support.items():
        if count["safe_changes"] < 30 or count["ou_days"] < 60:
            raise ValueError(f"pre-fit calibration support failed for {year}: {count}")
    geo = pd.read_csv(base / "C-081/pair_geometry.csv").drop_duplicates(["period", "track", "pair"])
    geo = geo.set_index(["period", "track", "pair"])
    arrays = {k: [] for k in ("unw", "coh", "up", "conncomp")}
    pair_parts, pixels = [], None
    for period in ("2020_2021", "2022_2024", "2025"):
        for track in ("ascending", "descending"):
            path = hub / f"06_data/cube/gold/mat_pairs_{period}_{track}.nc"
            with xr.open_dataset(path) as ds:
                t1, t2 = (pd.DatetimeIndex(pd.to_datetime(ds[c].values, utc=True)) for c in ("t1", "t2"))
                rev = ds.revisit_days.values
                wanted = 12 if period == "2022_2024" else 6
                keep = (rev == wanted) & (t1.year == t2.year)
                select = np.flatnonzero(keep)
                px = pd.DataFrame({"row": ds.row.values, "col": ds.col.values, "x": ds.x.values, "y": ds.y.values,
                                   "zone": ds.st_zone.values, "hard": ds.st_hard_target.values,
                                   "stable": ds.st_stable.values, "block": ds.st_spatial_block.values,
                                   "depth_m": ds.st_depth_in_mat_m.values.astype(float)})
                if pixels is None:
                    pixels = px
                elif not px.equals(pixels):
                    raise ValueError("cube pixel/static identity differs across periods/tracks")
                p = pd.DataFrame({"period": period, "track": track, "pair": ds.pair.values[keep],
                                  "t1": t1[keep], "t2": t2[keep], "year": t1.year[keep],
                                  "revisit_days": rev[keep], "platforms": ds.platforms.values[keep]})
                p["state_valid"] = True
                for root in ("flag_frozen_air", "flag_snow_om", "flag_snow_imgw"):
                    for side in ("t1", "t2"):
                        flag = boolean_flags(pd.Series(ds[f"drv_{root}_{side}"].values[keep]))
                        p["state_valid"] &= ~flag.fillna(True).to_numpy(bool)
                wet = [boolean_flags(pd.Series(ds[f"drv_flag_wet_any_{side}"].values[keep])) for side in ("t1", "t2")]
                p["state_valid"] &= wet[0].notna().to_numpy() & wet[1].notna().to_numpy()
                p["wet"] = wet[0].fillna(False).to_numpy(bool) | wet[1].fillna(False).to_numpy(bool)
                p["weather_valid"] = p.state_valid.copy()
                p["platform_valid"] = p.platforms.str.fullmatch(r"S1[ABC]/S1[ABC]", na=False)
                p["state_valid"] &= p.platform_valid
                flags = scoring.audit_pairs(p.assign(dummy=0.), truth.laser_surface_cm * 10,
                                             boolean_flags(truth.laser_ok), protocol, ["dummy"],
                                             excluded_intervals=intervals)
                p["evaluation_eligible"] = flags.truth_eligible.to_numpy() & p.state_valid.to_numpy()
                p["laser_increment_mm"] = flags.truth_inc_mm.to_numpy()
                p["truth_missing"] = flags.truth_missing.to_numpy()
                p["truth_qc_invalid"] = flags.truth_qc_invalid.to_numpy()
                p["excluded_interval"] = flags.excluded_interval.to_numpy()
                for key in ("unw", "coh", "conncomp"):
                    arrays[key].append(ds[key].isel(pair=select).transpose("pair", "pixel").values)
                up = np.empty((len(p), len(px)), dtype=np.float64)
                dx, dy = HYP3_CONTENT_SHIFT_M[40][track]
                for k, row in enumerate(p.itertuples()):
                    source = hub / geo.loc[(period, track, row.pair), "source"]
                    with rioxarray.open_rasterio(source, masked=True) as raster:
                        theta = raster.squeeze("band", drop=True).interp(
                            x=xr.DataArray(px.x.to_numpy() - dx, dims="pixel"),
                            y=xr.DataArray(px.y.to_numpy() - dy, dims="pixel")).values
                    up[k] = np.sin(theta)
                arrays["up"].append(up)
                pair_parts.append(p)
                print(f"Packaged {period} {track}: {len(p)} pairs", flush=True)
    mat = pixels.zone.eq(1)
    depth = pixels.loc[mat, "depth_m"]
    pixels["z"] = (pixels.depth_m - depth.mean()) / depth.std(ddof=0)
    plot = pd.read_csv(hub / "06_data/cube/silver/plot_units.csv").set_index("plot")
    p6 = (pixels.row == plot.loc["P6", "row"]) & (pixels.col == plot.loc["P6", "col"])
    if p6.sum() != 1:
        raise ValueError("P6 radar cell is not unique")
    pairs = pd.concat(pair_parts, ignore_index=True)
    out.mkdir(parents=True)
    pixels.to_csv(out / "pixels.csv", index=False)
    pairs.to_csv(out / "pairs.csv", index=False)
    daily.to_csv(out / "daily.csv", index=True)
    combined = {k: np.concatenate(v) for k, v in arrays.items()}
    np.savez_compressed(out / "radar.npz", **combined)
    manifest = {"ticket": "X-149", "stage": "input preparation only; no fitted outcome",
                "created_utc": datetime.now(timezone.utc).isoformat(), "code_commit": code,
                "preparation_version": version,
                "qa_correction": "Explicit positional daily interval mask; original v1/v2 exports retained.",
                "surface_training_support": support,
                "source_hashes": [{"path": p, "sha256": digest(REPO / p)} for p in source_paths],
                "preregistration_sha256": digest(prereg), "audit_sha256": digest(audit_path),
                "verified_frozen_inputs": checked, "p6_pixel": int(np.flatnonzero(p6)[0]),
                "z_definition": "float64 mean/population SD over fixed full mat mask",
                "array_schema": {k: {"shape": list(v.shape), "dtype": str(v.dtype)} for k, v in combined.items()},
                "table_schema": {"pixels": pixels.dtypes.astype(str).to_dict(),
                                 "pairs": pairs.dtypes.astype(str).to_dict(), "daily": daily.dtypes.astype(str).to_dict()},
                "files": [{"name": f.name, "bytes": f.stat().st_size, "sha256": digest(f)}
                          for f in sorted(out.iterdir()) if f.is_file()]}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("Hashed input bundle complete; no spatial/temporal model fitted.", flush=True)


if __name__ == "__main__":
    main()
