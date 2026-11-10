"""Block/year-balanced prediction errors and paired conditional uncertainty."""
from __future__ import annotations

import numpy as np
import pandas as pd


def point_errors(frame, years, *, min_pairs=20, min_blocks=10):
    """Equal years within each eligible block, then equal spatial-block weights."""
    q = frame[frame.year.isin(years) & frame.n_common.gt(0)]
    groups = q.groupby(["block", "year"])
    counts = groups.pair.nunique()
    sums = groups[["n_common", "sse_uniform", "sse_edge"]].sum()
    eligible = counts[counts >= min_pairs].reset_index().groupby("block").year.nunique()
    blocks = eligible[eligible == len(years)].index.to_numpy()
    if len(blocks) < min_blocks:
        return {"status": "insufficient spatial support", "blocks": len(blocks)}, blocks
    mse = sums.loc[sums.index.get_level_values("block").isin(blocks)]
    mse = mse[["sse_uniform", "sse_edge"]].div(mse.n_common, axis=0)
    per_block = mse.groupby("block").mean()
    rmse = np.sqrt(per_block.mean())
    uniform, edge = float(rmse.sse_uniform), float(rmse.sse_edge)
    return {"status": "scorable", "blocks": len(blocks), "rmse_uniform_mm": uniform,
            "rmse_edge_mm": edge, "gain_mm": uniform - edge,
            "relative_gain": (uniform - edge) / uniform if uniform > 0 else np.nan}, blocks


def paired_intervals(stats, years, *, days=28, draws=2000, seed=1729, min_pairs=20, min_blocks=10):
    """Resample time blocks jointly across tracks/candidates/space, within years.

    Fitted predictions stay fixed. Intervals are conditional on the fitted
    procedure, not a claim about training-set/whole-fen population uncertainty.
    """
    q = stats[stats.year.isin(years)].copy()
    q["t1"] = pd.to_datetime(q.t1, utc=True)
    origin = pd.to_datetime(q.year.astype(str) + "-01-01", utc=True)
    q["time_block"] = np.floor((q.t1 - origin).dt.total_seconds() / (days * 86400)).astype(int)
    rng = np.random.default_rng(seed)
    choices = {}
    for year in years:
        bins = np.sort(q.loc[(q.year == year) & q.n_common.gt(0), "time_block"].unique())
        weights = np.zeros((draws, len(bins)), dtype=int)
        for k in range(draws):
            sample = rng.integers(0, len(bins), len(bins)) if len(bins) else []
            weights[k] = np.bincount(sample, minlength=len(bins))
        choices[year] = (bins, weights)
    rows, samples = [], []
    for track, frame in q.groupby("track", sort=True):
        point, blocks = point_errors(frame, years, min_pairs=min_pairs, min_blocks=min_blocks)
        base = {"track": track, "years": ",".join(map(str, years)), "block_days": days, **point}
        if point["status"] != "scorable":
            rows.append(base)
            continue
        current = frame[frame.block.isin(blocks) & frame.n_common.gt(0)]
        min_time = min(current[current.year == year].time_block.nunique() for year in years)
        arrays = []
        for year in years:
            bins, weights = choices[year]
            g = current[current.year == year].groupby(["block", "time_block"])[
                ["n_common", "sse_uniform", "sse_edge"]].sum()
            # Fixed geometry and fixed occupied time-bin grid preserve all dependence.
            index = pd.MultiIndex.from_product([blocks, bins], names=["block", "time_block"])
            a = g.reindex(index, fill_value=0).to_numpy(float).reshape(len(blocks), len(bins), 3)
            arrays.append((a, weights))
        gains = np.full(draws, np.nan)
        for k in range(draws):
            errors = []
            for a, weights in arrays:
                weighted = np.einsum("btk,t->bk", a, weights[k])
                if (weighted[:, 0] <= 0).any():
                    errors = []
                    break
                errors.append(weighted[:, 1:] / weighted[:, :1])
            if errors:
                rmse = np.sqrt(np.mean(np.mean(errors, axis=0), axis=0))
                gains[k] = rmse[0] - rmse[1]
            samples.append({"track": track, "years": base["years"], "block_days": days,
                            "draw": k, "gain_mm": gains[k]})
        good = gains[np.isfinite(gains)]
        eligible = min_time >= 4 and len(good) >= .95 * draws
        lo, hi = np.percentile(good, [2.5, 97.5]) if eligible else (np.nan, np.nan)
        rows.append({**base, "status": "scorable" if eligible else "limited temporal support",
                     "minimum_time_blocks": min_time, "valid_draws": len(good),
                     "failed_draws": draws - len(good), "ci_low": lo, "ci_high": hi,
                     "material_gain": bool(eligible and lo > 0 and point["relative_gain"] >= .10)})
    return pd.DataFrame(rows), pd.DataFrame(samples)
