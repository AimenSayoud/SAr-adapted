"""X-148: prospective radar/local-WTD transect association; private outputs only.

Run through the register after committing this implementation and the private
specification. No scientific fit occurs on import or before the input guards.
"""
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

from insar_wetlands import publication_scoring as scoring
from insar_wetlands.cube.core import WAVELENGTH_MM
from insar_wetlands.paths import require_private_hub
from insar_wetlands.scoring import assert_preregistered
from insar_wetlands.transect_response import (
    boolean_flags,
    common_support,
    hourly_values,
    joint_bootstrap,
    strict_mean,
    unit_slope,
)

REPO = Path(__file__).resolve().parents[1]
UNITS = [f"P{i}" for i in range(1, 8)] + ["P8+P9"]
PERIODS = ("primary_2021", "secondary_2022_2024")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2 ** 20), b""):
            h.update(block)
    return h.hexdigest()


def git(*args):
    return subprocess.run(["git", "-C", str(REPO), *args], check=True,
                          text=True, capture_output=True).stdout.strip()


def guard(hub, prereg):
    """Freeze observed data/old source bytes; explicitly allow new registry entry."""
    assert_preregistered(prereg)
    critical = ["experiments/transect_response_x148.py", "src/insar_wetlands/transect_response.py",
                "src/insar_wetlands/publication_scoring.py", "config/register.yaml"]
    if git("status", "--porcelain", "--", *critical):
        raise RuntimeError("commit the final implementation and registry before fitting")
    for p in critical:
        git("ls-files", "--error-unmatch", p)
    frozen_path = hub / "08_deliverables/publication_tests/C-081/inputs_manifest.json"
    frozen = json.loads(frozen_path.read_text())
    verified = []
    for record in [*frozen["files"], *frozen["derived_files"]]:
        # This registry gains the newly committed entry; old source/data stay frozen.
        if record["path"] == "05_code/SAr-adapted/config/register.yaml":
            continue
        p = hub / record["path"]
        if not p.is_file() or p.stat().st_size != record["bytes"] or digest(p) != record["sha256"]:
            raise RuntimeError(f"C-081 input identity changed: {record['path']}")
        verified.append(record)
    return {"started_utc": datetime.now(timezone.utc).isoformat(), "code_commit": git("rev-parse", "HEAD"),
            "code_worktree": git("status", "--porcelain"), "preregistration_sha256": digest(prereg),
            "audit_manifest_sha256": digest(frozen_path), "verified_frozen_files": verified,
            "new_source_files": [{"path": p, "sha256": digest(REPO / p)} for p in critical],
            "seed": 1729, "bootstrap_draws": 2000,
            "expected_change": "config/register.yaml adds this experiment; historical sources remain frozen"}


def read_hourly(path):
    h = pd.read_csv(path, low_memory=False)
    h.index = pd.DatetimeIndex(pd.to_datetime(h.pop("time_utc"), utc=True, format="ISO8601"))
    if h.index.has_duplicates or not h.index.is_monotonic_increasing:
        raise ValueError("hourly source index is not unique/increasing")
    return h


def depth_changes(p, site, shift=0):
    out = np.full(len(p), np.nan)
    delta = pd.Timedelta(days=shift)
    for plot, g in p.groupby("plot"):
        source = site[f"wtd_{plot}_cm"]
        censor = boolean_flags(site[f"censored_{plot}"])
        a = hourly_values(source, censor, g.t1 + delta)
        b = hourly_values(source, censor, g.t2 + delta)
        out[g.index] = b - a
    return out


def load_observations(hub):
    cube = hub / "06_data/cube"
    p = pd.read_csv(cube / "gold/plots_pair.csv.gz", low_memory=False)
    for c in ("t1", "t2"):
        p[c] = pd.to_datetime(p[c], utc=True, format="ISO8601")
    same_year = p.t1.dt.year == p.t2.dt.year
    primary = same_year & (p.t1.dt.year == 2021) & (p.revisit_days == 6)
    secondary = same_year & p.t1.dt.year.between(2022, 2024) & (p.revisit_days == 12)
    p = p[(p.grid == "40m") & (primary | secondary)].copy().reset_index(drop=True)
    p["period_test"] = np.where(p.t1.dt.year == 2021, PERIODS[0], PERIODS[1])
    geo = pd.read_csv(hub / "08_deliverables/publication_tests/C-081/pair_geometry.csv")
    keys = ["period", "track", "pair", "plot"]
    p = p.merge(geo, on=keys, how="left", validate="one_to_one")
    if not p.los_u_pair.between(0, 1, inclusive="right").all():
        raise ValueError("missing/nonphysical pair geometry")
    site = read_hourly(cube / "silver/site_hourly.csv.gz")
    truth = read_hourly(cube / "gold/truth_laser_hourly.csv.gz")
    p = p[p.t1 >= truth.index.min()].copy().reset_index(drop=True)
    protocol = scoring.load_protocol(hub / "08_deliverables/insar_full_test/protocol.yaml")
    fills = pd.read_csv(hub / "08_deliverables/field_p6/laser_qc/interpolated.csv")
    intervals = list(zip(fills.start, fills.end))
    # Reuse the same truth mask for every transect unit; never use a target-derived proxy.
    pair_flags = []
    for _, g in p.drop_duplicates(["track", "pair"]).groupby("track"):
        audit = scoring.audit_pairs(g.assign(dummy=0.), truth.laser_surface_cm * 10,
                                    boolean_flags(truth.laser_ok), protocol, ["dummy"],
                                    excluded_intervals=intervals)
        pair_flags.append(audit[["track", "pair", "truth_missing", "truth_qc_invalid",
                                 "excluded_interval", "truth_eligible"]])
    p = p.merge(pd.concat(pair_flags), on=["track", "pair"], validate="many_to_one").reset_index(drop=True)
    p["platform_valid"] = p.platforms.str.fullmatch(r"S1[AB]/S1[AB]", na=False)
    for offset in (0, -56, -28, 28, 56):
        p[f"dwtd_{offset}"] = depth_changes(p, site, offset)
    p["radar_los_mm"] = -(p.unw_1x1 - p.ref_hard_unw) * WAVELENGTH_MM / (4 * np.pi)
    p["radar_vertical_mm"] = p.radar_los_mm / p.los_u_pair
    p["grassland_vertical_mm"] = -(p.unw_1x1 - p.ref_grassland_unw) * WAVELENGTH_MM / (4 * np.pi) / p.los_u_pair
    p["dry"] = (~boolean_flags(p.flag_wet_any_t1).fillna(True)
                 & ~boolean_flags(p.flag_wet_any_t2).fillna(True)).to_numpy(bool)
    with xr.open_dataset(cube / "silver/static_40m.nc") as st:
        rr, cc = p.row.to_numpy(int), p.col.to_numpy(int)
        p["depth_into_mat_m"] = st.depth_in_mat_m.values[rr, cc]
        p, neighbours = off_boardwalk(hub, p, st)
    return collapse_shared_cell(p), neighbours


def off_boardwalk(hub, p, st):
    """Fixed lateral cells; sample their own original pair look component."""
    import rioxarray

    from insar_wetlands.placement import HYP3_CONTENT_SHIFT_M

    coordinates, mapping = [], {}
    mask = (st.zone.values == 1) & (st.boardwalk_share.values == 0)
    for r in p.drop_duplicates("plot").itertuples():
        cells = []
        for sign in (-1, 1):
            for k in (1, 2, 3):
                col = int(r.col) + sign * k
                if 0 <= col < mask.shape[1] and mask[int(r.row), col]:
                    cells.append((int(r.row), col))
                    break
        mapping[r.plot] = cells
        for row, col in cells:
            coordinates.append({"plot": r.plot, "row": row, "col": col,
                                "x": float(st.x.values[col]), "y": float(st.y.values[row])})
    unique = sorted({cell for cells in mapping.values() for cell in cells})
    p["off_boardwalk_mm"] = np.nan
    p["off_boardwalk_cells"] = p["plot"].map(lambda plot: len(mapping[plot]))
    if not unique:
        return p, pd.DataFrame(coordinates)
    rr, cc = np.array(unique).T
    xx, yy = st.x.values[cc], st.y.values[rr]
    indices = {cell: k for k, cell in enumerate(unique)}
    for (period, track), g in p.groupby(["period", "track"]):
        with xr.open_dataset(hub / f"06_data/cube/silver/ifg_{period}_{track}.nc") as ds:
            if "relocated" not in ds.attrs.get("geolocation", ""):
                raise ValueError("boardwalk sensitivity requires the corrected cube")
            phase = ds.unw.sel(pair=g.pair.unique()).isel(
                y=xr.DataArray(rr, dims="cell"), x=xr.DataArray(cc, dims="cell")).load()
        dx, dy = HYP3_CONTENT_SHIFT_M[40][track]
        for pair, q in g.groupby("pair"):
            source = hub / q.source.iloc[0]
            with rioxarray.open_rasterio(source, masked=True) as raster:
                theta = raster.squeeze("band", drop=True).interp(
                    x=xr.DataArray(xx - dx, dims="cell"),
                    y=xr.DataArray(yy - dy, dims="cell")).values
            up = np.sin(theta)
            if not (np.isfinite(up).all() and ((up > 0) & (up <= 1)).all()):
                raise ValueError("invalid off-boardwalk pair geometry")
            los = -(phase.sel(pair=pair).values - q.ref_hard_unw.iloc[0]) * WAVELENGTH_MM / (4 * np.pi)
            vertical = los / up
            for r in q.itertuples():
                cell_values = vertical[[indices[c] for c in mapping[r.plot]]]
                # A missing neighbour observation remains missing; no data-adaptive footprint.
                if len(cell_values) and np.isfinite(cell_values).all():
                    p.loc[r.Index, "off_boardwalk_mm"] = float(np.median(cell_values))
    return p, pd.DataFrame(coordinates)


def collapse_shared_cell(p):
    keys = ["period_test", "track", "pair"]
    a = p[p["plot"] == "P8"].set_index(keys).sort_index()
    b = p[p["plot"] == "P9"].set_index(keys).sort_index()
    if not a.index.equals(b.index):
        raise ValueError("P8/P9 pair support differs")
    for c in ("row", "col", "unw_1x1", "ref_hard_unw", "ref_grassland_unw", "los_u_pair"):
        if not np.allclose(a[c], b[c], atol=1e-10, rtol=0, equal_nan=True):
            raise ValueError(f"P8/P9 radar-cell equivalence failed: {c}")
    p = p[p["plot"] != "P9"].copy()
    p["unit"] = p["plot"].replace({"P8": "P8+P9"})
    shared = p["plot"] == "P8"
    lookup = pd.MultiIndex.from_frame(p.loc[shared, keys])
    p["dwtd_p8"] = p["dwtd_0"]
    p["dwtd_p9"] = p["dwtd_0"]
    for offset in (0, -56, -28, 28, 56):
        x, y = a[f"dwtd_{offset}"].reindex(lookup), b[f"dwtd_{offset}"].reindex(lookup)
        p.loc[shared, f"dwtd_{offset}"] = strict_mean([x, y])
        if offset == 0:
            p.loc[shared, "dwtd_p8"] = x.to_numpy()
            p.loc[shared, "dwtd_p9"] = y.to_numpy()
    geometry = p.drop_duplicates("unit").set_index("unit").loc[UNITS].depth_into_mat_m
    if not np.isfinite(geometry).all() or geometry.std(ddof=0) == 0:
        raise ValueError("invalid fixed transect geometry")
    z = (geometry - geometry.mean()) / geometry.std(ddof=0)
    p["z"] = p.unit.map(z)
    return p.reset_index(drop=True)


def make_case(p, name):
    q = p.copy()
    units = UNITS
    q["dwtd_cm"] = q.dwtd_0
    q["radar_mm"] = q.radar_vertical_mm
    if name in ("P8_depth", "P9_depth"):
        q["dwtd_cm"] = q["dwtd_p8" if name == "P8_depth" else "dwtd_p9"]
    if name == "grassland_reference":
        q["radar_mm"] = q.grassland_vertical_mm
    if name == "LOS":
        q["radar_mm"] = q.radar_los_mm
    if name == "off_boardwalk":
        q["radar_mm"] = q.off_boardwalk_mm
    if name == "interior_80m":
        q = q[q.depth_into_mat_m >= 80].copy()
        units = [u for u in UNITS if u in set(q.unit)]
    q["wtd_missing_or_censored"] = ~np.isfinite(q.dwtd_cm)
    q["radar_missing"] = ~np.isfinite(q.radar_mm)
    finite = np.isfinite(q[["dwtd_cm", "radar_mm", "z"]]).all(axis=1)
    q["eligible"] = q.truth_eligible & q.platform_valid & finite
    if name == "dry":
        q["eligible"] &= q.dry
    if name.startswith("shift_"):
        shift = int(name.removeprefix("shift_"))
        q["dwtd_cm"] = q[f"dwtd_{shift}"]
        q["shifted_wtd_missing_or_censored"] = ~np.isfinite(q.dwtd_cm)
        # Include both shifted and unshifted observations on identical support.
        q["eligible"] &= np.isfinite(q.dwtd_cm)
    q["common_support"] = common_support(q, units)
    return q, units


def table(frame):
    if frame.empty:
        return "No supported rows."
    return frame.to_html(index=False, float_format=lambda v: f"{v:.4g}", border=0, escape=True)


def write_report(out, summary, units, native, verdict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
    for track, g in units[(units.case == "primary") & (units.period_test == PERIODS[0])
                          & (units.block_days == 28)].groupby("track"):
        x = g.depth_into_mat_m.to_numpy()
        y = g.slope_mm_per_cm.to_numpy()
        line = axes[0].plot(x, y, "o-", label=track)[0]
        finite = np.isfinite(g.ci_low) & np.isfinite(g.ci_high)
        axes[0].vlines(x[finite], g.ci_low[finite], g.ci_high[finite], color=line.get_color())
    if not axes[0].lines:
        axes[0].text(.5, .5, "Insufficient common support\nfor registered unit fits", ha="center", transform=axes[0].transAxes)
    else:
        axes[0].legend()
    axes[0].set(xlabel="Distance into mat (m)", ylabel="Radar response (vertical mm / WTD cm)",
                title="Observed transect response, 2021")
    desc = native[(native.case == "primary") & (native.period_test == PERIODS[0])]
    for track, g in desc.groupby("track"):
        axes[1].plot(g.depth_into_mat_m, g.wtd_change_sd_cm, "o-", label=track)
    axes[1].set(xlabel="Distance into mat (m)", ylabel="SD of delivered WTD change (cm)",
                title="Hydrological variation (native eligible dates)")
    axes[1].legend()
    fig.savefig(out / "transect.png", dpi=180)
    plt.close(fig)
    main = summary[summary.case == "primary"]
    readme = f"""# X-148 — observed radar response to delivered local WTD

Generated from the committed prospective specification and implementation. All years were previously explored.

**Primary interpretation:** {verdict['interpretation']}

Primary track results and all fixed sensitivities are in `summary.csv`; unit fits/intervals in `unit_coefficients.csv`;
native counts/variation in `native_units.csv`; every eligibility decision in `eligibility.csv`; evaluated common-support
observations in `common_observations.csv`. Block draws and failures are retained. `run_manifest.json` pins source/data.

![Transect response](transect.png)

This is radar–depth association, not nine-site surface-displacement validation. P8/P9 are one radar cell. WTD is the
delivered gap-filled depth; unknown original fill flags and anchoring/corrections limit mechanism/independence claims.
Vertical projection assumes negligible horizontal motion. A positive gradient does not prove zero edge motion or
unique buoyancy. In-sample comparator error is descriptive; predictive spatial validation belongs to X-149.

All uncertainties are paired calendar-block percentile intervals. Few blocks limit interpretation; unsupported
rows and failed draws are retained. The 56-day sensitivity is not substituted for the fixed 28-day primary.
"""
    (out / "README.md").write_text(readme)
    image = base64.b64encode((out / "transect.png").read_bytes()).decode()
    body = f"""<!doctype html><html lang="en"><meta charset="utf-8"><title>X-148 transect review</title>
<style>body{{font:16px/1.6 system-ui;margin:2rem auto;max-width:1250px;padding:0 1rem;color:#172d35}}
table{{border-collapse:collapse;font-size:13px;white-space:nowrap}}td,th{{padding:6px 9px;border-bottom:1px solid #ddd}}
.scroll{{overflow:auto;border:1px solid #ddd;margin:1rem 0}}img{{width:100%}}h1,h2{{line-height:1.2}}</style>
<h1>X-148: radar and local water-table-depth response</h1><p><b>{html.escape(verdict['interpretation'])}</b></p>
<p>Eight radar units, including one shared P8/P9 cell. Empirical association with delivered WTD; direct surface truth
exists at P6 only. All study years have informed development. Common dates, known censoring, pair-specific look vectors
and current laser QC/datum/fill exclusions are fixed before fitting. Unknown original WTD filling/correction history
remains a limitation. Vertical projection assumes negligible horizontal motion.</p>
<p><code>b_depth</code> is the change in radar response (mm per cm of WTD change) per one standard deviation of the
fixed eight-unit distance coordinate. Primary units use vertical projection; the LOS sensitivity uses LOS mm.
Calendar blocks are assigned by the first endpoint. Unit fits use intercepts; edge response is estimated freely.</p>
<img alt="Observed transect response and WTD variation" src="data:image/png;base64,{image}">
<h2>Registered primary and secondary results</h2><div class="scroll">{table(main)}</div>
<h2>All fixed sensitivities</h2><p>Shift diagnostics use intersection support; their unshifted counterparts appear
as separate rows. No winning lag or alternative primary is selected. Error reductions are in-sample descriptions.</p>
<div class="scroll">{table(summary)}</div><h2>Common-date unit slopes and intervals</h2>
<div class="scroll">{table(units)}</div><h2>Native unit support and variability</h2>
<div class="scroll">{table(native)}</div><p>Source tables and manifests are stored beside this page. These results
have not been inserted into the manuscript or used to change the registered method.</p></html>"""
    (out / "Review.html").write_text(body)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--attempt", default="run01")
    args = parser.parse_args()
    if not args.attempt.isalnum():
        raise ValueError("attempt must be alphanumeric")
    hub = require_private_hub()
    base = hub / "08_deliverables/publication_tests"
    prereg = base / "preregistration/X-148.yaml"
    out = base / "X-148" / args.attempt
    if out.exists():
        raise FileExistsError("retain old attempt; use a new attempt ID and document the reason")
    manifest = guard(hub, prereg)
    out.mkdir(parents=True)
    (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("Input hashes and committed specification/code verified; preparing observations.", flush=True)
    p, neighbours = load_observations(hub)
    p.to_csv(out / "input_observations.csv.gz", index=False)
    neighbours.to_csv(out / "off_boardwalk_cells.csv", index=False)
    p.drop_duplicates("unit")[["unit", "plot", "row", "col", "depth_into_mat_m", "z"]].to_csv(out / "unit_geometry.csv", index=False)
    cases = ["primary", "P8_depth", "P9_depth", "dry", "interior_80m", "grassland_reference", "LOS", "off_boardwalk",
             "shift_-56", "shift_-28", "shift_28", "shift_56"]
    summaries, unit_rows, draws, native_rows, eligibility, common_rows = [], [], [], [], [], []
    for period, pg in p.groupby("period_test", sort=True):
        origin = "2021-01-01T00:00:00Z" if period == PERIODS[0] else "2022-01-01T00:00:00Z"
        for name in cases:
            q, units = make_case(pg, name)
            variants = [(name, q)]
            if name.startswith("shift_"):
                variants.append((name + "_unshifted", q.assign(dwtd_cm=q.dwtd_0)))
            for label, case in variants:
                common = case[case.common_support].copy()
                eligibility.append(case.assign(case=label))
                common_rows.append(common.assign(case=label))
                for (track, unit), g in case.groupby(["track", "unit"]):
                    good = g[g.eligible]
                    supported = len(good) >= 20 and good.dwtd_cm.std(ddof=0) > 0
                    native_rows.append({"period_test": period, "case": label, "track": track, "unit": unit,
                                        "candidate_pairs": len(g), "eligible_pairs": len(good),
                                        "common_pairs": int(g.common_support.sum()),
                                        "depth_into_mat_m": g.depth_into_mat_m.iloc[0],
                                        "wtd_change_sd_cm": good.dwtd_cm.std(ddof=0),
                                        "slope_mm_per_cm": unit_slope(good) if supported else np.nan})
                for days in (28, 56):
                    result, slopes, samples = joint_bootstrap(common, units, days=days, origin=origin)
                    # Even wholly unsupported tracks must have a visible result row.
                    missing = set(case.track) - set(result.get("track", []))
                    if missing:
                        result = pd.concat([result, pd.DataFrame([{"track": t, "pairs": 0, "block_days": days,
                                                                  "occupied_blocks": 0, "status": "insufficient pairs"}
                                                                 for t in sorted(missing)])], ignore_index=True)
                    for frame, target in ((result, summaries), (slopes, unit_rows), (samples, draws)):
                        if not frame.empty:
                            target.append(frame.assign(period_test=period, case=label))
                print(f"Finished {period}: {label}", flush=True)
    summary = pd.concat(summaries, ignore_index=True)
    # Ensure stable schemas even if the registered common-support requirement fails everywhere.
    summary = summary.reindex(columns=list(dict.fromkeys([*summary.columns, "b_depth", "ci_low", "ci_high"])))
    slopes = pd.concat(unit_rows, ignore_index=True) if unit_rows else pd.DataFrame(
        columns=["unit", "case", "period_test", "block_days", "track", "slope_mm_per_cm", "ci_low", "ci_high"])
    geometry = p.drop_duplicates("unit").set_index("unit").depth_into_mat_m
    slopes["depth_into_mat_m"] = slopes.unit.map(geometry)
    native = pd.DataFrame(native_rows)
    primary = summary[(summary.case == "primary") & (summary.period_test == PERIODS[0]) & (summary.block_days == 28)]
    supported = primary[(primary.status == "supported") & (primary.ci_low > 0)].track.tolist()
    if len(supported) == 2:
        interpretation = "Positive primary response gradient on both tracks; association does not uniquely establish buoyancy."
    elif len(supported) == 1:
        interpretation = f"Positive primary response gradient supported on {supported[0]} only."
    else:
        interpretation = "The registered primary test does not establish a positive gradient on either track; inspect support and intervals."
    verdict = {"interpretation": interpretation, "positive_primary_tracks": supported,
               "primary_rows": json.loads(primary.to_json(orient="records")),
               "not_independent_surface_validation": True}
    for name, frame in (("summary", summary), ("unit_coefficients", slopes), ("native_units", native)):
        frame.to_csv(out / f"{name}.csv", index=False)
    pd.concat(eligibility, ignore_index=True).to_csv(out / "eligibility.csv.gz", index=False)
    pd.concat(common_rows, ignore_index=True).to_csv(out / "common_observations.csv.gz", index=False)
    if draws:
        pd.concat(draws, ignore_index=True).to_csv(out / "bootstrap_draws.csv.gz", index=False)
    (out / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")
    write_report(out, summary, slopes, native, verdict)
    manifest["completed_utc"] = datetime.now(timezone.utc).isoformat()
    manifest["outputs"] = [{"path": f.name, "bytes": f.stat().st_size, "sha256": digest(f)}
                           for f in sorted(out.iterdir()) if f.is_file() and f.name != "run_manifest.json"]
    (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(interpretation, flush=True)


if __name__ == "__main__":
    main()
