"""Fold-clean P6 point temporal fusion, ablations and paired block-bootstrap scoring for X-150."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize_scalar
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .cube.core import WAVELENGTH_MM
from .fusion2 import ou_precision

HYDRO_DETECT_FEATURES = [
    "coh_3x3",
    "revisit_days",
    "abs_driver_dh_mm",
    "wet_ends",
    "is_summer",
    "abs_d_vh_db",
    "is_desc",
]
NO_HYDRO_DETECT_FEATURES = [
    "coh_3x3",
    "revisit_days",
    "wet_ends",
    "is_summer",
    "abs_d_vh_db",
    "is_desc",
]


def fit_zero_hydro_ou(daily: pd.DataFrame, excluded_year: int) -> dict:
    """Profile stationary OU likelihood on valid training laser segments with g fixed to 0."""
    d = daily
    valid = (d.index.year != excluded_year) & d.laser_valid.to_numpy(bool) & np.isfinite(d.laser_mm.to_numpy(float))
    segments = []
    for _, part in d[valid].groupby("segment"):
        if len(part) < 8:
            continue
        r = part.laser_mm.to_numpy(float)
        t = (part.index - part.index[0]).total_seconds().to_numpy(float) / 86400.0
        segments.append((t, r - r.mean()))
    n = sum(len(r) for _, r in segments)
    if n < 60:
        raise ValueError("insufficient training laser days for zero-hydrology OU prior")

    def profile(log_tau: float, return_sigma: bool = False) -> float:
        tau = float(np.exp(log_tau))
        ss, logdet = 0.0, 0.0
        for t, r in segments:
            dt = np.diff(t)
            phi = np.exp(-dt / tau)
            var = -np.expm1(-2.0 * dt / tau)
            ss += float(r[0] ** 2 + np.sum((r[1:] - phi * r[:-1]) ** 2 / var))
            logdet += float(np.log(var).sum())
        sigma2 = max(ss / n, 1e-12)
        return float(np.sqrt(sigma2)) if return_sigma else 0.5 * (n * np.log(sigma2) + logdet)

    fit = minimize_scalar(profile, bounds=(np.log(1.0), np.log(365.0)), method="bounded")
    if not fit.success:
        raise ValueError("zero-hydrology OU calibration did not converge")
    return {
        "g_mm_per_cm": 0.0,
        "tau_days": float(np.exp(fit.x)),
        "sigma_r_mm": profile(float(fit.x), True),
        "training_ou_days": int(n),
        "training_segments": len(segments),
        "excluded_year": int(excluded_year),
        "training_laser_years": sorted(map(int, set(d.index[valid].year))),
    }


def driver_pair_increments(t1: pd.Series | pd.DatetimeIndex, t2: pd.Series | pd.DatetimeIndex,
                           driver_series: pd.Series, g_mm_per_cm: float) -> np.ndarray:
    """Compute vertical prior increments g * (W(t2) - W(t1)) at pair endpoints."""
    if g_mm_per_cm == 0.0:
        return np.zeros(len(t1), dtype=float)
    d1 = pd.DatetimeIndex(pd.to_datetime(t1, utc=True)).normalize()
    d2 = pd.DatetimeIndex(pd.to_datetime(t2, utc=True)).normalize()
    idx = pd.DatetimeIndex(pd.to_datetime(driver_series.index, utc=True)).normalize()
    w = pd.Series(driver_series.to_numpy(float), index=idx)
    dw = w.reindex(d2).to_numpy(float) - w.reindex(d1).to_numpy(float)
    return float(g_mm_per_cm) * dw


def fit_detectability_model(
    pairs: pd.DataFrame,
    driver_series: pd.Series,
    g_mm_per_cm: float,
    excluded_year: int,
    *,
    include_driver: bool = True,
    c_reg: float = 1.0,
    seed: int = 1729,
    min_train_pairs: int = 50,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Fit logistic detectability strictly outside ``excluded_year`` (both endpoints)."""
    p = pairs.copy()
    t1 = pd.to_datetime(p.t1, utc=True)
    t2 = pd.to_datetime(p.t2, utc=True)
    dh_vert = driver_pair_increments(t1, t2, driver_series, g_mm_per_cm if include_driver else 0.0)
    abs_driver_los = np.abs(dh_vert * p.los_u_pair.to_numpy(float))
    p["abs_driver_dh_mm"] = abs_driver_los
    features = HYDRO_DETECT_FEATURES if include_driver else NO_HYDRO_DETECT_FEATURES

    outside_year = (t1.dt.year.to_numpy() != excluded_year) & (t2.dt.year.to_numpy() != excluded_year)
    train_mask = (
        outside_year
        & p.detect_train_eligible.to_numpy(bool)
        & (p.revisit_days.to_numpy(float) <= 24)
        & np.isfinite(p.y_los_mm.to_numpy(float))
        & np.isfinite(p.truth_inc_mm.to_numpy(float))
        & np.isfinite(p.los_u_pair.to_numpy(float))
    )
    if int(train_mask.sum()) < min_train_pairs:
        raise ValueError(f"insufficient detectability training pairs for fold {excluded_year}: {int(train_mask.sum())}")

    truth_los = p.truth_inc_mm.to_numpy(float) * p.los_u_pair.to_numpy(float)
    match = (np.abs(p.y_los_mm.to_numpy(float) - truth_los) < (WAVELENGTH_MM / 8.0)).astype(int)
    y_train = match[train_mask]
    if len(np.unique(y_train)) < 2:
        raise ValueError(f"detectability training labels lack both classes in fold {excluded_year}")

    x_raw = p[features].to_numpy(float)
    x_train_raw = x_raw[train_mask]
    with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
        __import__("warnings").simplefilter("ignore", RuntimeWarning)
        medians = np.nanmedian(x_train_raw, axis=0)
    if not np.isfinite(medians).all():
        raise ValueError(f"non-finite feature median in detectability fold {excluded_year}")

    x_train = np.where(np.isfinite(x_train_raw), x_train_raw, medians)
    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(max_iter=2000, C=c_reg, random_state=seed),
    )
    model.fit(x_train, y_train)
    x_all = np.where(np.isfinite(x_raw), x_raw, medians)
    probs = model.predict_proba(x_all)[:, 1]

    train_years = sorted(map(int, set(t1[train_mask].dt.year) | set(t2[train_mask].dt.year)))
    info = {
        "excluded_year": int(excluded_year),
        "include_driver": bool(include_driver),
        "features": list(features),
        "medians": [float(v) for v in medians],
        "training_pairs": int(train_mask.sum()),
        "positive_rate": float(y_train.mean()),
        "training_years": train_years,
    }
    return probs, abs_driver_los, info


def smooth_point_increments(
    pairs: pd.DataFrame,
    driver_series: pd.Series,
    g_mm_per_cm: float,
    tau_days: float,
    sigma_r_mm: float,
) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    """Exact OU posterior for node levels and pair increments at P6."""
    t1 = pd.DatetimeIndex(pd.to_datetime(pairs.t1, utc=True))
    t2 = pd.DatetimeIndex(pd.to_datetime(pairs.t2, utc=True))
    nodes = pd.DatetimeIndex(sorted(set(t1) | set(t2)))
    if len(nodes) < 2:
        raise ValueError("need at least two acquisition nodes to smooth increments")
    t_days = (nodes - nodes[0]).total_seconds().to_numpy(float) / 86400.0
    i = nodes.get_indexer(t1)
    j = nodes.get_indexer(t2)
    if (i < 0).any() or (j < 0).any() or (j <= i).any():
        raise ValueError("invalid pair endpoint ordering relative to nodes")

    idx_norm = pd.DatetimeIndex(pd.to_datetime(driver_series.index, utc=True)).normalize()
    w_series = pd.Series(driver_series.to_numpy(float), index=idx_norm)
    prior_nodes = (
        float(g_mm_per_cm) * w_series.reindex(nodes.normalize()).to_numpy(float)
        if g_mm_per_cm != 0.0
        else np.zeros(len(nodes), dtype=float)
    )
    if not np.isfinite(prior_nodes).all():
        raise ValueError("non-finite prior values at acquisition nodes")

    prior_inc = prior_nodes[j] - prior_nodes[i]
    y_vert = pairs.y_vert_mm.to_numpy(float)
    sigma_vert = pairs.sigma_vert_mm.to_numpy(float)
    usable = (
        pairs.obs_usable.to_numpy(bool)
        & np.isfinite(y_vert)
        & np.isfinite(sigma_vert)
        & (sigma_vert > 0)
        & np.isfinite(prior_inc)
    )
    if not usable.any():
        raise ValueError("no usable radar increments for smoother")

    iu, ju = i[usable], j[usable]
    obs_res = y_vert[usable] - prior_inc[usable]
    su = sigma_vert[usable]
    m = len(obs_res)
    n = len(nodes)
    d_mat = sp.csr_matrix(
        (np.r_[-np.ones(m), np.ones(m)], (np.r_[np.arange(m), np.arange(m)], np.r_[iu, ju])),
        shape=(m, n),
    )
    w_mat = sp.diags(1.0 / (su ** 2))
    prec = (ou_precision(t_days, float(tau_days), float(sigma_r_mm)) + d_mat.T @ w_mat @ d_mat).tocsc()
    r_mean = np.asarray(spla.spsolve(prec, d_mat.T @ (obs_res / (su ** 2))), dtype=float)
    cov = np.linalg.inv(prec.toarray())
    node_sd = np.sqrt(np.maximum(np.diag(cov), 0.0))

    h_nodes = prior_nodes + r_mean
    inc_mean = h_nodes[j] - h_nodes[i]
    inc_var = cov[j, j] + cov[i, i] - 2.0 * cov[i, j]
    inc_sd = np.sqrt(np.maximum(inc_var, 0.0))

    node_df = pd.DataFrame(
        {
            "time_utc": nodes,
            "h_mm": h_nodes,
            "h_sd_mm": node_sd,
            "prior_mm": prior_nodes,
            "r_mm": r_mean,
        }
    )
    return node_df, {
        "increment_mm": inc_mean,
        "increment_sd_mm": inc_sd,
        "prior_increment_mm": prior_inc,
    }


def paired_temporal_intervals(
    pair_frame: pd.DataFrame,
    years: list[int],
    candidate_cols: list[str],
    comparator_cols: list[str],
    *,
    days: int = 28,
    draws: int = 2000,
    seed: int = 1729,
    min_pairs: int = 20,
    pool_years: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Paired calendar-block bootstrap RMSE comparisons on identical P6 pair support.

    When ``pool_years=False``, MSE is weighted equally across ``years`` and every
    year in ``years`` must have at least ``min_pairs`` common valid pairs on that
    track. When ``pool_years=True``, common valid pairs are pooled across ``years``
    and the pooled set must have at least ``min_pairs`` pairs.
    """
    q = pair_frame[pair_frame.year.isin(years)].copy()
    q["t1"] = pd.to_datetime(q.t1, utc=True)
    origin = pd.to_datetime(q.year.astype(str) + "-01-01", utc=True)
    q["time_block"] = np.floor((q.t1 - origin).dt.total_seconds() / (days * 86400.0)).astype(int)

    all_cols = list(dict.fromkeys([*candidate_cols, *comparator_cols]))
    common = q.truth_eligible.to_numpy(bool) & np.isfinite(q.truth_inc_mm.to_numpy(float))
    for col in all_cols:
        common &= np.isfinite(q[col].to_numpy(float))
    q["common_eval"] = common

    rng = np.random.default_rng(seed)
    year_choices: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for year in years:
        bins = np.sort(q.loc[(q.year == year) & q.common_eval, "time_block"].unique())
        weights = np.zeros((draws, len(bins)), dtype=int)
        for k in range(draws):
            sample = rng.integers(0, len(bins), len(bins)) if len(bins) else []
            weights[k] = np.bincount(sample, minlength=len(bins))
        year_choices[int(year)] = (bins, weights)

    rows, draw_rows = [], []
    for track in sorted(q.track.unique()):
        tf = q[(q.track == track) & q.common_eval].copy()
        per_year_counts = {int(y): int((tf.year == y).sum()) for y in years}
        if pool_years:
            total_pairs = len(tf)
            support_ok = total_pairs >= min_pairs
            occ_blocks = int(tf.set_index(["year", "time_block"]).index.nunique()) if total_pairs else 0
        else:
            total_pairs = sum(per_year_counts.values())
            support_ok = all(per_year_counts[int(y)] >= min_pairs for y in years)
            occ_blocks = (
                min(int(tf[tf.year == y].time_block.nunique()) for y in years)
                if support_ok
                else 0
            )

        for comp in comparator_cols:
            for cand in candidate_cols:
                if comp == cand:
                    continue
                base = {
                    "track": track,
                    "years": ",".join(map(str, years)),
                    "aggregation": "pooled" if pool_years else "equal_year_mse",
                    "block_days": int(days),
                    "comparator": comp,
                    "candidate": cand,
                    "common_pairs": int(total_pairs),
                    "year_pair_counts": ",".join(f"{y}:{per_year_counts[int(y)]}" for y in years),
                    "minimum_time_blocks": int(occ_blocks),
                }
                if not support_ok:
                    rows.append({**base, "status": "insufficient pair support"})
                    continue

                err_comp = (tf[comp].to_numpy(float) - tf.truth_inc_mm.to_numpy(float)) ** 2
                err_cand = (tf[cand].to_numpy(float) - tf.truth_inc_mm.to_numpy(float)) ** 2
                tf_err = tf.assign(sse_comp=err_comp, sse_cand=err_cand, n_obs=1.0)

                if pool_years:
                    rmse_comp = float(np.sqrt(np.mean(err_comp)))
                    rmse_cand = float(np.sqrt(np.mean(err_cand)))
                else:
                    ymse_comp = [ float(tf_err.loc[tf_err.year == y, "sse_comp"].mean()) for y in years ]
                    ymse_cand = [ float(tf_err.loc[tf_err.year == y, "sse_cand"].mean()) for y in years ]
                    rmse_comp = float(np.sqrt(np.mean(ymse_comp)))
                    rmse_cand = float(np.sqrt(np.mean(ymse_cand)))

                gain_mm = rmse_comp - rmse_cand
                rel_gain = gain_mm / rmse_comp if rmse_comp > 0 else np.nan

                year_arrays = []
                for year in years:
                    bins, weights = year_choices[int(year)]
                    g = tf_err[tf_err.year == year].groupby("time_block")[["n_obs", "sse_comp", "sse_cand"]].sum()
                    arr = g.reindex(bins, fill_value=0.0).to_numpy(float)
                    year_arrays.append((arr, weights))

                gains = np.full(draws, np.nan)
                for k in range(draws):
                    if pool_years:
                        tot_n, tot_comp, tot_cand = 0.0, 0.0, 0.0
                        for arr, weights in year_arrays:
                            if len(arr):
                                w = weights[k]
                                tot_n += float(np.dot(w, arr[:, 0]))
                                tot_comp += float(np.dot(w, arr[:, 1]))
                                tot_cand += float(np.dot(w, arr[:, 2]))
                        if tot_n > 0:
                            gains[k] = float(np.sqrt(tot_comp / tot_n) - np.sqrt(tot_cand / tot_n))
                    else:
                        ym_comp, ym_cand = [], []
                        valid_draw = True
                        for arr, weights in year_arrays:
                            w = weights[k]
                            n_y = float(np.dot(w, arr[:, 0])) if len(arr) else 0.0
                            if n_y <= 0:
                                valid_draw = False
                                break
                            ym_comp.append(float(np.dot(w, arr[:, 1])) / n_y)
                            ym_cand.append(float(np.dot(w, arr[:, 2])) / n_y)
                        if valid_draw:
                            gains[k] = float(np.sqrt(np.mean(ym_comp)) - np.sqrt(np.mean(ym_cand)))

                    draw_rows.append(
                        {
                            "track": track,
                            "years": base["years"],
                            "aggregation": base["aggregation"],
                            "block_days": int(days),
                            "comparator": comp,
                            "candidate": cand,
                            "draw": int(k),
                            "gain_mm": float(gains[k]) if np.isfinite(gains[k]) else np.nan,
                        }
                    )

                good = gains[np.isfinite(gains)]
                eligible = occ_blocks >= 4 and len(good) >= 0.95 * draws
                lo, hi = (
                    (float(np.percentile(good, 2.5)), float(np.percentile(good, 97.5)))
                    if eligible
                    else (np.nan, np.nan)
                )
                rows.append(
                    {
                        **base,
                        "status": "scorable" if eligible else "limited temporal support",
                        "rmse_comparator_mm": rmse_comp,
                        "rmse_candidate_mm": rmse_cand,
                        "gain_mm": gain_mm,
                        "relative_gain": rel_gain,
                        "valid_draws": int(len(good)),
                        "failed_draws": int(draws - len(good)),
                        "ci_low": lo,
                        "ci_high": hi,
                        "material_gain": bool(eligible and lo > 0 and rel_gain >= 0.10),
                    }
                )
    return pd.DataFrame(rows), pd.DataFrame(draw_rows)
