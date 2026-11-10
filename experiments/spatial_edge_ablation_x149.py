"""X-149 crossed spatial/year ablation. Scientific execution is Colab-only."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from insar_wetlands import fusion3 as f3
from insar_wetlands.cube.core import WAVELENGTH_MM
from insar_wetlands.paths import require_private_hub
from insar_wetlands.publication_prior import fit_surface_prior, fit_water_driver
from insar_wetlands.scoring import assert_preregistered
from insar_wetlands.spatial_raft import (
    aggregate,
    fit_shape,
    geometric_masks,
    reconstruct,
    referenced_observations,
)
from insar_wetlands.spatial_scores import paired_intervals
from insar_wetlands.transect_response import boolean_flags

REPO = Path(__file__).resolve().parents[1]
YEARS = (2021, 2022, 2023, 2024, 2025)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(2 ** 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git(*args):
    return subprocess.run(["git", "-C", str(REPO), *args], text=True, capture_output=True, check=True).stdout.strip()


def hosted_colab():
    try:
        return Path("/content").is_dir() and importlib.util.find_spec("google.colab") is not None
    except (ImportError, ValueError):
        return False


def load_inputs(hub, prereg):
    assert_preregistered(prereg)
    critical = ["experiments/spatial_edge_ablation_x149.py", "tools/run_private_colab.py",
                "src/insar_wetlands/spatial_raft.py", "src/insar_wetlands/spatial_scores.py",
                "src/insar_wetlands/publication_prior.py", "src/insar_wetlands/fusion3.py",
                "src/insar_wetlands/fusion2.py"]
    if git("status", "--porcelain", "--", *critical):
        raise RuntimeError("commit all consumed model source before fitting")
    for p in critical:
        git("ls-files", "--error-unmatch", p)
    committed = yaml.safe_load(git("show", "HEAD:config/register.yaml"))
    current = yaml.safe_load((REPO / "config/register.yaml").read_text())
    entry = "spatial_edge_ablation_x149"
    if entry not in committed["entries"] or committed["entries"][entry] != current["entries"].get(entry):
        raise RuntimeError("scientific entry is not committed")
    root = hub / "08_deliverables/publication_tests/X-149/inputs_v2"
    m = json.loads((root / "manifest.json").read_text())
    if digest(prereg) != m["preregistration_sha256"]:
        raise ValueError("bundle and prospective specification differ")
    for f in m["files"]:
        path = root / f["name"]
        if path.stat().st_size != f["bytes"] or digest(path) != f["sha256"]:
            raise ValueError(f"bundle input changed: {f['name']}")
    pixels = pd.read_csv(root / "pixels.csv", float_precision="round_trip")
    pairs = pd.read_csv(root / "pairs.csv", float_precision="round_trip")
    for c in ("t1", "t2"):
        pairs[c] = pd.to_datetime(pairs[c], utc=True, format="ISO8601")
    for c in ("state_valid", "evaluation_eligible", "wet"):
        pairs[c] = boolean_flags(pairs[c]).fillna(False).to_numpy(bool)
    daily = pd.read_csv(root / "daily.csv", float_precision="round_trip", index_col=0)
    daily.index = pd.DatetimeIndex(pd.to_datetime(daily.index, utc=True, format="ISO8601"))
    daily["laser_valid"] = boolean_flags(daily.laser_valid).fillna(False).to_numpy(bool)
    with np.load(root / "radar.npz", allow_pickle=False) as f:
        radar = {k: f[k] for k in f.files}
    for k, array in radar.items():
        if list(array.shape) != m["array_schema"][k]["shape"] or str(array.dtype) != m["array_schema"][k]["dtype"]:
            raise ValueError("array schema differs from frozen preparation")
    identity = {"code_commit": git("rev-parse", "HEAD"), "code_worktree": git("status", "--porcelain"),
                "source_hashes": [{"path": p, "sha256": digest(REPO / p)} for p in critical],
                "input_manifest_sha256": digest(root / "manifest.json"),
                "preregistration_sha256": digest(prereg), "preparation_code_commit": m["code_commit"],
                "array_schema": m["array_schema"], "p6_pixel": m["p6_pixel"]}
    return pixels, pairs, daily, radar, identity


def noise_calibration(los, coherence, pairs, mask, year, revisit):
    """Same fold-specific noise parameters for both candidate models."""
    if not mask.any():
        raise ValueError("stable calibration cells absent")
    results = {}
    for wet in (False, True):
        use = (pairs.year.ne(year) & pairs.revisit_days.eq(revisit) & pairs.state_valid & pairs.wet.eq(wet)).to_numpy()
        e = los[use][:, mask].ravel()
        c = coherence[use][:, mask].ravel()
        ok = np.isfinite(e) & np.isfinite(c) & (c > 0) & (c < 1)
        e, c = e[ok], c[ok]
        bins = np.floor(c / .05).astype(int)
        centres, sd, counts = [], [], []
        for bin_id in np.unique(bins):
            values = e[bins == bin_id]
            spread = f3.robust_sd(values)
            if len(values) >= 200 and np.isfinite(spread) and spread > 0:
                centres.append(bin_id * .05 + .025); sd.append(spread); counts.append(len(values))
        if len(centres) < 5:
            raise ValueError(f"insufficient noise bins: year={year} revisit={revisit} wet={wet}")
        result = f3.fit_noise(np.array(centres), np.array(sd), np.array(counts))
        if not np.isfinite([result["looks"], result["floor_mm"]]).all() or result["looks"] <= 0:
            raise ValueError("nonphysical noise calibration")
        results[str(wet)] = {**result, "bins": len(centres), "samples": int(sum(counts)),
                             "training_pairs": int(use.sum()), "excluded_year": year}
    return results


def aggregate_sigma(coherence, up, vertical, masks, pairs, noise):
    sd = np.full_like(vertical[:, masks["mat"]], np.nan, dtype=float)
    for wet in (False, True):
        rows = np.flatnonzero(pairs.wet.eq(wet).to_numpy())
        par = noise[str(wet)]
        value = f3.crb_sigma_mm(coherence[rows][:, masks["mat"]], par["looks"], par["floor_mm"])
        sd[rows] = value / up[rows][:, masks["mat"]]
    sd[~np.isfinite(vertical[:, masks["mat"]])] = np.nan
    with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", RuntimeWarning)
        sigma = np.nanmedian(sd, axis=1)
    sigma[~pairs.state_valid.to_numpy()] = np.nan
    return sigma


def score_pair_rows(raw, predictions, eligible):
    u, e, hu, he = predictions
    observed = eligible[:, None] & np.isfinite(raw)
    common = observed & np.isfinite(u) & np.isfinite(e)
    return pd.DataFrame({"n_observed": observed.sum(axis=1),
                         "n_uniform": (observed & np.isfinite(u)).sum(axis=1),
                         "n_edge": (observed & np.isfinite(e)).sum(axis=1),
                         "n_common": common.sum(axis=1),
                         "sse_uniform": np.where(common, (u - raw) ** 2, 0).sum(axis=1),
                         "sse_edge": np.where(common, (e - raw) ** 2, 0).sum(axis=1),
                         "sse_hydro_uniform": np.where(common, (hu - raw) ** 2, 0).sum(axis=1),
                         "sse_hydro_edge": np.where(common, (he - raw) ** 2, 0).sum(axis=1)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--attempt", default="run01")
    args = parser.parse_args()
    if not hosted_colab():
        raise RuntimeError("the registered spatial scientific fit must run on hosted Colab")
    if not args.attempt.isalnum():
        raise ValueError("use an alphanumeric attempt ID")
    hub = require_private_hub()
    base = hub / "08_deliverables/publication_tests"
    prereg = base / "preregistration/X-149_v2.yaml"
    out = base / "X-149" / args.attempt
    if out.exists():
        raise FileExistsError("old attempt must be retained")
    pixels, pairs, daily, radar, identity = load_inputs(hub, prereg)
    out.mkdir(parents=True)
    (out / "masks").mkdir(); (out / "predictions").mkdir()
    identity["started_utc"] = datetime.now(timezone.utc).isoformat()
    (out / "run_manifest.json").write_text(json.dumps(identity, indent=2) + "\n")
    print("Inputs and committed source verified; fitting training-only priors.", flush=True)
    priors, drivers = {}, {}
    for year in YEARS:
        surface = fit_surface_prior(daily, year)
        driver, _, water = fit_water_driver(daily, year)
        priors[year] = {"surface": surface, "water": water}
        drivers[year] = driver
    (out / "prior_parameters.json").write_text(json.dumps(priors, indent=2) + "\n")
    mat = pixels.zone.eq(1).to_numpy()
    blocks = np.sort(pixels.loc[mat, "block"].unique())
    p6 = int(identity["p6_pixel"])
    z = pixels.z.to_numpy(float)
    fold_rows, scores, p6_rows = [], [], []
    for buffer in (1, 2):
        for block in blocks:
            masks = geometric_masks(pixels, int(block), buffer)
            stable_ids = np.flatnonzero(masks["stable"])
            rng = np.random.default_rng(1729 + int(block))
            picked = rng.choice(stable_ids, min(600, len(stable_ids)), replace=False)
            noise_mask = np.zeros(len(pixels), bool); noise_mask[picked] = True
            assert not (noise_mask & masks["excluded"]).any()
            np.savez_compressed(out / "masks" / f"block{block}_buffer{buffer}.npz", **masks, noise_sample=noise_mask)
            los, vertical, reference = referenced_observations(radar["unw"], radar["up"], radar["conncomp"],
                                                              masks["hard"], WAVELENGTH_MM)
            median, finite_cells = aggregate(vertical, masks["mat"])
            for year in YEARS:
                revisit = 6 if year in (2021, 2025) else 12
                training = (pairs.year.ne(year) & pairs.revisit_days.eq(revisit) & pairs.state_valid).to_numpy()
                testing = (pairs.year.eq(year) & pairs.revisit_days.eq(revisit)).to_numpy()
                q = pairs[testing].reset_index(drop=True)
                shape = fit_shape(vertical[training], z, masks["mat"], z[mat])
                scale = 1 + shape["b"] * (z - shape["z_ref"])
                if np.min(scale[mat]) < .01 - 1e-12:
                    raise RuntimeError("shape scale violated the fixed constraint")
                noise = noise_calibration(los, radar["coh"], pairs, noise_mask, year, revisit)
                sigma = aggregate_sigma(radar["coh"][testing], radar["up"][testing], vertical[testing], masks, q, noise)
                med = median[testing].copy(); med[~q.state_valid.to_numpy()] = np.nan
                par = priors[year]["surface"]
                pred = []
                for a6, a in ((1., np.ones(len(pixels))), (float(scale[p6]), scale)):
                    result = reconstruct(q, med, sigma, drivers[year], par["g_mm_per_cm"],
                                         par["tau_days"], par["sigma_r_mm"], a_p6=a6)
                    target = a[masks["target"]]
                    pred.append(result["increment"][:, None] * target)
                    pred.append(result["prior_increment"][:, None] * target)
                u, hu, e, he = pred
                raw = vertical[testing][:, masks["target"]]
                eligible = q.evaluation_eligible.to_numpy(bool)
                stats = score_pair_rows(raw, (u, e, hu, he), eligible)
                for c in ("track", "pair", "t1", "t2", "year", "evaluation_eligible"):
                    stats[c] = q[c].to_numpy()
                stats["block"], stats["buffer"] = int(block), buffer
                scores.append(stats)
                np.savez_compressed(out / "predictions" / f"block{block}_year{year}_buffer{buffer}.npz",
                                    pair_index=np.flatnonzero(testing), target_pixel=np.flatnonzero(masks["target"]),
                                    raw_radar=raw, uniform=u, edge=e, hydro_uniform=hu, hydro_edge=he,
                                    evaluation_eligible=eligible)
                if masks["target"][p6]:
                    column = np.flatnonzero(np.flatnonzero(masks["target"]) == p6)[0]
                    for k in range(len(q)):
                        p6_rows.append({"buffer": buffer, "year": year, "track": q.track.iloc[k],
                                        "pair": q.pair.iloc[k], "eligible": bool(eligible[k]),
                                        "laser_mm": q.laser_increment_mm.iloc[k], "uniform_mm": u[k, column],
                                        "edge_mm": e[k, column], "hydro_uniform_mm": hu[k, column],
                                        "hydro_edge_mm": he[k, column]})
                fold_rows.append({"block": int(block), "buffer": buffer, "year": year, "revisit_days": revisit,
                                  **shape, "a_p6": float(scale[p6]), "target_cells": int(masks["target"].sum()),
                                  "reference_cells": int(masks["hard"].sum()), "noise_cells": len(picked),
                                  "training_years": ",".join(map(str, sorted(set(pairs.loc[training, "year"])))),
                                  "training_tracks": ",".join(sorted(set(pairs.loc[training, "track"]))),
                                  "test_pairs": len(q), "usable_median_pairs": int(np.isfinite(med).sum()),
                                  "reference_finite_pairs": int(np.isfinite(reference[testing]).sum()),
                                  "minimum_aggregate_cells": int(finite_cells[testing].min()),
                                  "noise_parameters": json.dumps(noise, sort_keys=True)})
                print(f"Completed block={block} buffer={buffer} year={year}", flush=True)
            pd.DataFrame(fold_rows).to_csv(out / "fold_parameters.csv", index=False)
    stats = pd.concat(scores, ignore_index=True)
    stats.to_csv(out / "paired_errors.csv.gz", index=False)
    pd.DataFrame(p6_rows).to_csv(out / "p6_laser_check.csv", index=False)
    results, boot = [], []
    for buffer in (1, 2):
        for name, years in (("primary", [2021, 2025]), ("secondary", [2022, 2023, 2024]),
                            *((f"year_{year}", [year]) for year in YEARS)):
            for days in (28, 56):
                summary, draws = paired_intervals(stats[stats.buffer == buffer], years, days=days)
                if not summary.empty:
                    results.append(summary.assign(comparison=name, buffer=buffer))
                if not draws.empty:
                    boot.append(draws.assign(comparison=name, buffer=buffer))
    summary = pd.concat(results, ignore_index=True)
    summary.to_csv(out / "summary.csv", index=False)
    if boot:
        pd.concat(boot, ignore_index=True).to_csv(out / "bootstrap_draws.csv.gz", index=False)
    primary = summary[(summary.comparison == "primary") & (summary.buffer == 1) & (summary.block_days == 28)]
    material = primary.loc[primary.material_gain.eq(True), "track"].tolist() if "material_gain" in primary else []
    interpretation = ("Material predictive edge benefit on both tracks." if len(material) == 2 else
                      f"Material predictive edge benefit on {material[0]} only." if len(material) == 1 else
                      "The primary test does not establish material predictive edge benefit.")
    verdict = {"interpretation": interpretation, "material_primary_tracks": material,
               "primary": json.loads(primary.to_json(orient="records")),
               "target": "held-out referenced radar increments; not surface truth everywhere",
               "interval_scope": "conditional paired time-block uncertainty; fitted procedure held fixed"}
    (out / "verdict.json").write_text(json.dumps(verdict, indent=2) + "\n")
    (out / "README.md").write_text("# X-149 — crossed block/year edge ablation\n\n" + interpretation +
        "\n\nSource: summary.csv, paired_errors.csv.gz, fold_parameters.csv, prediction/mask archives. "
        "The primary target is raw radar, not a model-shaped map or inferred WTD truth. "
        "Time-block intervals condition on the fitted procedure. All exploratory years and fixed sensitivities remain labelled.\n")
    identity["completed_utc"] = datetime.now(timezone.utc).isoformat()
    identity["outputs"] = [{"path": str(f.relative_to(out)), "bytes": f.stat().st_size, "sha256": digest(f)}
                           for f in sorted(out.rglob("*")) if f.is_file() and f.name != "run_manifest.json"]
    (out / "run_manifest.json").write_text(json.dumps(identity, indent=2) + "\n")
    print(interpretation, flush=True)


if __name__ == "__main__":
    main()
