"""Training-only water driver and surface/OU calibration for publication tests."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import lsq_linear, minimize_scalar


def surface_training_support(daily, excluded_year):
    """Count fixed calibration eligibility without fitting any coefficient."""
    d = daily
    valid = ((d.index.year != excluded_year) & d.laser_valid.to_numpy(bool)
             & np.isfinite(d.wtd_cm.to_numpy(float)))
    keep = (valid[:-6] & valid[6:]
            & (d.segment.to_numpy()[:-6] == d.segment.to_numpy()[6:])
            & (d.index.year[:-6] == d.index.year[6:]))
    sizes = d[valid].groupby("segment").size()
    return {"safe_changes": int(keep.sum()), "ou_days": int(sizes[sizes >= 8].sum())}


def fit_water_driver(daily, excluded_year):
    """Bounded daily bucket; no held-year state enters fit/floor/initialisation."""
    d = daily
    w, rain, pet = (d[c].to_numpy(float) for c in ("wtd_cm", "rain_mm", "pet_mm"))
    train = d.index.year != excluded_year
    valid = train & np.isfinite(w) & np.isfinite(rain) & np.isfinite(pet)
    use = valid[:-1] & valid[1:]
    if use.sum() < 60:
        raise ValueError("insufficient adjacent training water observations")
    x = np.column_stack([rain[:-1], -pet[:-1], -w[:-1], np.ones(len(w) - 1)])[use]
    target = np.diff(w)[use]
    fit = lsq_linear(x, target, bounds=([0, 0, 0, -np.inf], [np.inf, np.inf, 1, np.inf]))
    if not fit.success:
        raise ValueError("bucket calibration did not converge")
    a, b, c, k = fit.x
    first = int(np.flatnonzero(valid)[0])
    floor = float(np.percentile(w[valid], 1))
    simulated = np.full(len(w), np.nan)
    simulated[first] = w[first]
    for t in range(first, len(w) - 1):
        if np.isfinite(rain[t]) and np.isfinite(pet[t]) and np.isfinite(simulated[t]):
            simulated[t + 1] = max(floor, simulated[t] + a * rain[t] - b * pet[t] - c * simulated[t] + k)
    forcing = pd.Series(np.where(np.isfinite(w), w, simulated), index=d.index)
    par = {"rain": float(a), "pet": float(b), "drainage": float(c), "intercept": float(k),
           "floor_cm": floor, "initial_time": str(d.index[first]), "initial_cm": float(w[first]),
           "training_changes": int(use.sum()), "excluded_year": int(excluded_year),
           "training_water_years": sorted(map(int, set(d.index[valid].year)))}
    return forcing, pd.Series(simulated, index=d.index), par


def fit_surface_prior(daily, excluded_year):
    """Physical response from safe increments; OU likelihood within train segments."""
    d = daily
    train = d.index.year != excluded_year
    valid = train & d.laser_valid.to_numpy(bool) & np.isfinite(d.wtd_cm.to_numpy(float))
    # Segment IDs are prepared from datum/fill/quality gaps without using fitted outcomes.
    a = d.iloc[:-6]
    b = d.iloc[6:]
    keep = (valid[:-6] & valid[6:] & (a.segment.to_numpy() == b.segment.to_numpy())
            & (a.index.year == b.index.year))
    dw = d.wtd_cm.to_numpy()[6:] - d.wtd_cm.to_numpy()[:-6]
    dh = d.laser_mm.to_numpy()[6:] - d.laser_mm.to_numpy()[:-6]
    if keep.sum() < 30 or np.sum(dw[keep] ** 2) <= 0:
        raise ValueError("insufficient training laser/water increments")
    g = float(np.sum(dw[keep] * dh[keep]) / np.sum(dw[keep] ** 2))
    residual = d.laser_mm - g * d.wtd_cm
    segments = []
    for _, part in d[valid].groupby("segment"):
        if len(part) < 8:
            continue
        r = residual.reindex(part.index).to_numpy(float)
        t = (part.index - part.index[0]).total_seconds().to_numpy() / 86400
        segments.append((t, r - r.mean()))
    n = sum(len(r) for _, r in segments)
    if n < 60:
        raise ValueError("insufficient training OU residual days")

    def profile(log_tau, return_sigma=False):
        tau = np.exp(log_tau)
        ss, logdet = 0., 0.
        for t, r in segments:
            phi = np.exp(-np.diff(t) / tau)
            var = -np.expm1(-2 * np.diff(t) / tau)
            ss += r[0] ** 2 + np.sum((r[1:] - phi * r[:-1]) ** 2 / var)
            logdet += np.log(var).sum()
        sigma2 = max(float(ss / n), 1e-12)
        return float(np.sqrt(sigma2)) if return_sigma else .5 * (n * np.log(sigma2) + logdet)

    fit = minimize_scalar(profile, bounds=(np.log(1.), np.log(365.)), method="bounded")
    if not fit.success:
        raise ValueError("OU calibration did not converge")
    return {"g_mm_per_cm": g, "tau_days": float(np.exp(fit.x)),
            "sigma_r_mm": profile(fit.x, True), "training_changes": int(keep.sum()),
            "training_ou_days": n, "training_segments": len(segments), "excluded_year": int(excluded_year),
            "training_laser_years": sorted(map(int, set(d.index[valid].year)))}
