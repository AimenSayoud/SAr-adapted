"""Fixed transect association models and joint calendar-block uncertainty.

No field data, locations or fitted results are bundled here. Depth is a local
hydrological covariate; it is not treated as measured surface displacement.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def boolean_flags(values: pd.Series) -> pd.Series:
    """Parse explicit boolean flags; missing stays unknown and other tokens fail."""
    mapping = {"true": True, "false": False, "1": True, "0": False,
               "1.0": True, "0.0": False}
    text = values.astype("string").str.lower()
    bad = text.notna() & ~text.isin(mapping)
    if bad.any():
        raise ValueError(f"unrecognised boolean flags in {values.name}")
    return text.map(mapping).astype("boolean")


def hourly_values(values, censored, times):
    """Interpolate adjacent hourly values only when both are finite/uncensored.

    A missing/censored hour is never skipped. Exact hours need only that sample.
    The caller supplies the already harmonised hourly source and its flags.
    """
    if (not isinstance(values.index, pd.DatetimeIndex) or values.index.tz is None
            or values.index.has_duplicates or not values.index.is_monotonic_increasing
            or not (values.index == values.index.floor("h")).all()):
        raise ValueError("source must have unique ordered whole-hour timezone-aware timestamps")
    if not values.index.equals(censored.index) or not pd.api.types.is_bool_dtype(censored.dtype):
        raise ValueError("censor flags must be boolean with the exact source index")
    times = pd.DatetimeIndex(pd.to_datetime(times, utc=True))
    lo, hi = times.floor("h"), times.ceil("h")
    a, b = (values.reindex(t).to_numpy(float) for t in (lo, hi))
    valid = np.isfinite(a) & np.isfinite(b)
    for t in (lo, hi):
        valid &= ~censored.reindex(t).fillna(True).to_numpy(bool)
    weight = (times - lo).total_seconds().to_numpy() / 3600
    return np.where(valid, a * (1 - weight) + b * weight, np.nan)


def strict_mean(arrays):
    """Equal mean requiring every well; never silently change shared-cell forcing."""
    x = np.column_stack(arrays).astype(float)
    return np.where(np.isfinite(x).all(axis=1), x.mean(axis=1), np.nan)


def common_support(frame, units):
    """Keep dates eligible at every fixed radar unit; reject duplicate units."""
    keys = ["track", "pair"]
    if frame.duplicated([*keys, "unit"]).any():
        raise ValueError("duplicate radar unit in a pair")
    if set(frame.unit) - set(units):
        raise ValueError("unexpected radar unit")
    counts = frame[frame.eligible].groupby(keys).unit.nunique()
    index = pd.MultiIndex.from_frame(frame[keys])
    return frame.eligible & (counts.reindex(index).fillna(0).to_numpy() == len(units))


def _solve(x, y, weights):
    weights = np.asarray(weights, float)
    keep = weights > 0
    x, y, w = x[keep], y[keep], weights[keep]
    if len(y) < x.shape[1]:
        raise ValueError("rank-deficient model")
    root = np.sqrt(w)
    beta, _, rank, _ = np.linalg.lstsq(x * root[:, None], y * root, rcond=None)
    if rank != x.shape[1]:
        raise ValueError("rank-deficient model")
    rmse = float(np.sqrt(np.average((y - x @ beta) ** 2, weights=w)))
    return beta, rmse


def _design(frame, units):
    if not np.isfinite(frame[["dwtd_cm", "z", "radar_mm"]]).all().all():
        raise ValueError("nonfinite model input")
    intercepts = np.column_stack([(frame.unit == u).to_numpy(float) for u in units])
    dw, z, y = (frame[c].to_numpy(float) for c in ("dwtd_cm", "z", "radar_mm"))
    return np.column_stack([intercepts, dw, dw * z]), y


def fit_response(frame, units, weights=None):
    """Unit intercepts plus common WTD slope and its distance interaction."""
    x, y = _design(frame, units)
    weights = np.ones(len(frame)) if weights is None else weights
    beta, rmse = _solve(x, y, weights)
    _, null_rmse = _solve(x[:, :-1], y, weights)
    return {"b0": float(beta[-2]), "b_depth": float(beta[-1]),
            "rmse_mm": rmse, "uniform_response_rmse_mm": null_rmse}


def unit_slope(frame, weights=None):
    x = np.column_stack([np.ones(len(frame)), frame.dwtd_cm.to_numpy(float)])
    w = np.ones(len(frame)) if weights is None else weights
    beta, _ = _solve(x, frame.radar_mm.to_numpy(float), w)
    return float(beta[1])


def calendar_blocks(times, days, origin):
    t = pd.DatetimeIndex(pd.to_datetime(times, utc=True))
    return np.floor((t - pd.Timestamp(origin)).total_seconds() / (days * 86400)).astype(int)


def joint_bootstrap(frame, units, *, days=28, origin="2021-01-01T00:00:00Z",
                    draws=2000, seed=1729, min_pairs=20, min_blocks=4):
    """Fit tracks separately while resampling the same blocks across all tracks.

    ``frame`` contains common-support observations only. Resampled block
    multiplicities are weighted OLS, algebraically equal to duplicated rows.
    Point eligibility is fixed before resampling; failed fits remain failures.
    """
    frame = frame.copy().reset_index(drop=True)
    frame["block"] = calendar_blocks(frame.t1, days, origin)
    blocks = np.sort(frame.block.unique())
    rng = np.random.default_rng(seed)
    # The draw plan is shared even when tracks have different acquisition dates.
    draw_weights = np.zeros((draws, len(blocks)), dtype=int)
    for k in range(draws):
        sample = rng.integers(0, len(blocks), size=len(blocks)) if len(blocks) else []
        draw_weights[k] = np.bincount(sample, minlength=len(blocks))
    tracks, slopes, samples = [], [], []
    for track, g in frame.groupby("track", sort=True):
        g = g.reset_index(drop=True)
        n = g.pair.nunique()
        base = {"track": track, "pairs": n, "block_days": days,
                "occupied_blocks": g.block.nunique(), "joint_blocks": len(blocks),
                "draws_requested": draws}
        counts = g.groupby("unit").pair.nunique()
        if set(counts.index) != set(units) or not counts.eq(n).all():
            raise ValueError("bootstrap requires common complete dates at every unit")
        if n < min_pairs:
            tracks.append({**base, "status": "insufficient pairs"})
            continue
        if any(g[g.unit == u].dwtd_cm.std(ddof=0) == 0 for u in units):
            tracks.append({**base, "status": "insufficient WTD variation"})
            continue
        point = fit_response(g, units)
        unit_points = {u: unit_slope(g[g.unit == u]) for u in units}
        x, y = _design(g, units)
        unit_models = []
        for u in units:
            mask = (g.unit == u).to_numpy()
            unit_models.append((mask, np.column_stack([np.ones(mask.sum()),
                                                       g.dwtd_cm.to_numpy()[mask]]), y[mask]))
        beta = np.full((draws, 2), np.nan)
        unit_draws = np.full((draws, len(units)), np.nan)
        block_index = np.searchsorted(blocks, g.block.to_numpy())
        for k, multiplicities in enumerate(draw_weights):
            w = multiplicities[block_index]
            try:
                coef, _ = _solve(x, y, w)
                beta[k] = [coef[-1], coef[-2]]
            except ValueError:
                pass
            for j, (mask, ux, uy) in enumerate(unit_models):
                try:
                    coef, _ = _solve(ux, uy, w[mask])
                    unit_draws[k, j] = coef[1]
                except ValueError:
                    pass
            samples.append({"track": track, "block_days": days, "draw": k,
                            "b_depth": beta[k, 0], "b0": beta[k, 1]})
        valid = int(np.isfinite(beta[:, 0]).sum())
        infer = base["occupied_blocks"] >= min_blocks and valid >= .95 * draws
        lo, hi = np.nanpercentile(beta[:, 0], [2.5, 97.5]) if infer else (np.nan, np.nan)
        tracks.append({**base, **point, "valid_draws": valid, "failed_draws": draws - valid,
                       "ci_low": lo, "ci_high": hi,
                       "status": "supported" if infer else "limited bootstrap support"})
        for j, u in enumerate(units):
            good = int(np.isfinite(unit_draws[:, j]).sum())
            ok = base["occupied_blocks"] >= min_blocks and good >= .95 * draws
            lo, hi = np.nanpercentile(unit_draws[:, j], [2.5, 97.5]) if ok else (np.nan, np.nan)
            slopes.append({**base, "unit": u, "slope_mm_per_cm": unit_points[u],
                           "ci_low": lo, "ci_high": hi, "valid_draws": good,
                           "failed_draws": draws - good})
    return pd.DataFrame(tracks), pd.DataFrame(slopes), pd.DataFrame(samples)
