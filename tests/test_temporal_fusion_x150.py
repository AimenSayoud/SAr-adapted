"""Synthetic unit tests for X-150 fold-clean temporal fusion, ablations and paired bootstrap."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from insar_wetlands.temporal_fusion_x150 import (
    HYDRO_DETECT_FEATURES,
    NO_HYDRO_DETECT_FEATURES,
    driver_pair_increments,
    fit_detectability_model,
    fit_zero_hydro_ou,
    paired_temporal_intervals,
    smooth_point_increments,
)


def synthetic_daily() -> pd.DataFrame:
    idx = pd.date_range("2020-01-01", "2023-12-31", freq="D", tz="UTC")
    rng = np.random.default_rng(1729)
    n = len(idx)
    r = np.zeros(n)
    phi = np.exp(-1.0 / 25.0)
    sd = 6.0 * np.sqrt(1.0 - phi ** 2)
    for k in range(1, n):
        r[k] = phi * r[k - 1] + rng.normal(0.0, sd)
    w = -15.0 + 4.0 * np.sin(np.arange(n) / 30.0)
    return pd.DataFrame(
        {
            "wtd_cm": w,
            "laser_mm": r,
            "laser_valid": True,
            "segment": idx.year,
        },
        index=idx,
    )


def synthetic_pairs() -> tuple[pd.DataFrame, pd.Series]:
    rng = np.random.default_rng(42)
    idx = pd.date_range("2020-01-01", "2023-12-31", freq="D", tz="UTC")
    driver = pd.Series(-10.0 + 5.0 * np.sin(np.arange(len(idx)) / 18.0), index=idx)
    rows = []
    for year in (2020, 2021, 2022, 2023):
        starts = pd.date_range(f"{year}-02-01", f"{year}-11-15", freq="6D", tz="UTC")
        for track in ("ascending", "descending"):
            offset = pd.Timedelta("0D") if track == "ascending" else pd.Timedelta("3D")
            for t1 in starts:
                t1_t = t1 + offset
                t2_t = t1_t + pd.Timedelta("6D")
                coh = float(rng.uniform(0.25, 0.85))
                dw = float(driver.loc[t2_t.normalize()] - driver.loc[t1_t.normalize()])
                truth_inc = 2.0 * dw + float(rng.normal(0.0, 1.5))
                miss = rng.uniform() > coh
                err = float(rng.normal(0.0, 1.0)) + (18.0 if miss else 0.0)
                los_u = 0.78 if track == "ascending" else 0.74
                rows.append(
                    {
                        "track": track,
                        "t1": t1_t,
                        "t2": t2_t,
                        "year": year,
                        "revisit_days": 6,
                        "coh_3x3": coh,
                        "wet_ends": int(rng.integers(0, 3)),
                        "is_summer": int(t1_t.month in (6, 7, 8)),
                        "abs_d_vh_db": float(abs(rng.normal(0.0, 0.8))),
                        "is_desc": int(track == "descending"),
                        "los_u_pair": los_u,
                        "truth_inc_mm": truth_inc,
                        "y_los_mm": truth_inc * los_u + err,
                        "detect_train_eligible": True,
                    }
                )
    # Add one cross-year boundary pair touching 2021 to verify two-sided endpoint exclusion
    rows.append(
        {
            "track": "ascending",
            "t1": pd.Timestamp("2020-12-28T00:00:00Z"),
            "t2": pd.Timestamp("2021-01-03T00:00:00Z"),
            "year": 2020,
            "revisit_days": 6,
            "coh_3x3": 0.5,
            "wet_ends": 1,
            "is_summer": 0,
            "abs_d_vh_db": 0.4,
            "is_desc": 0,
            "los_u_pair": 0.78,
            "truth_inc_mm": 2.0,
            "y_los_mm": 1.5,
            "detect_train_eligible": True,
        }
    )
    return pd.DataFrame(rows), driver


def test_zero_hydro_ou_excludes_held_year_and_fails_on_shortage():
    d = synthetic_daily()
    base = fit_zero_hydro_ou(d, 2021)
    perturbed = d.copy()
    perturbed.loc[perturbed.index.year == 2021, "laser_mm"] += 1e6
    again = fit_zero_hydro_ou(perturbed, 2021)
    assert base == again
    assert 2021 not in base["training_laser_years"]
    assert base["g_mm_per_cm"] == 0.0
    assert 5.0 < base["tau_days"] < 120.0
    assert base["sigma_r_mm"] > 0.0

    with pytest.raises(ValueError, match="insufficient"):
        fit_zero_hydro_ou(d.iloc[:40], 2021)


def test_driver_pair_increments_and_zero_gain():
    idx = pd.date_range("2021-01-01", periods=10, freq="D", tz="UTC")
    w = pd.Series(np.arange(10, dtype=float), index=idx)
    t1 = pd.Series([idx[1], idx[3]])
    t2 = pd.Series([idx[4], idx[8]])
    inc = driver_pair_increments(t1, t2, w, 2.5)
    np.testing.assert_allclose(inc, [7.5, 12.5])
    np.testing.assert_allclose(driver_pair_increments(t1, t2, w, 0.0), [0.0, 0.0])


def test_detectability_fit_excludes_both_endpoints_in_held_year_and_driver_toggle():
    pairs, driver = synthetic_pairs()
    p1, dh1, info1 = fit_detectability_model(pairs, driver, 2.0, 2021, include_driver=True)

    changed_pairs = pairs.copy()
    touches_2021 = (changed_pairs.t1.dt.year == 2021) | (changed_pairs.t2.dt.year == 2021)
    changed_pairs.loc[touches_2021, ["coh_3x3", "abs_d_vh_db", "truth_inc_mm", "y_los_mm"]] += 1e5
    changed_driver = driver.copy()
    changed_driver.loc[changed_driver.index.year == 2021] += 1e5

    p2, _, info2 = fit_detectability_model(changed_pairs, changed_driver, 2.0, 2021, include_driver=True)
    assert info1 == info2
    assert 2021 not in info1["training_years"]
    assert info1["features"] == HYDRO_DETECT_FEATURES
    np.testing.assert_allclose(p1[~touches_2021], p2[~touches_2021], atol=1e-12)
    assert (dh1 >= 0).all()

    p_no, dh_no, info_no = fit_detectability_model(pairs, driver, 0.0, 2021, include_driver=False)
    p_no2, _, info_no2 = fit_detectability_model(pairs, driver + 5000.0, 99.0, 2021, include_driver=False)
    assert info_no["features"] == NO_HYDRO_DETECT_FEATURES
    assert info_no == info_no2
    np.testing.assert_allclose(dh_no, 0.0)
    np.testing.assert_allclose(p_no, p_no2, atol=1e-12)

    with pytest.raises(ValueError, match="insufficient"):
        fit_detectability_model(pairs.iloc[:20], driver, 2.0, 2021, min_train_pairs=50)


def test_smoother_matches_dense_gaussian_conditioning_and_reduces_single_track_noise():
    idx = pd.date_range("2021-03-01", "2021-05-30", freq="D", tz="UTC")
    t_days_all = np.arange(len(idx), dtype=float)
    w = pd.Series(4.0 * np.sin(t_days_all / 12.0), index=idx)
    g = 2.0
    tau = 18.0
    sigma_r = 5.0
    rng = np.random.default_rng(7)
    r_true = 3.0 * np.cos(t_days_all / 15.0)
    h_true = pd.Series(g * w.to_numpy() + r_true, index=idx)

    rows = []
    for track, offset, noise_sd in (("ascending", 0, 4.0), ("descending", 3, 1.5)):
        acqs = pd.date_range(idx[0] + pd.Timedelta(days=offset), idx[-1], freq="6D", tz="UTC")
        for t1, t2 in zip(acqs[:-1], acqs[1:]):
            true_inc = float(h_true.loc[t2] - h_true.loc[t1])
            rows.append(
                {
                    "track": track,
                    "t1": t1,
                    "t2": t2,
                    "y_vert_mm": true_inc + float(rng.normal(0.0, noise_sd)),
                    "sigma_vert_mm": noise_sd,
                    "obs_usable": True,
                    "truth_inc_mm": true_inc,
                }
            )
    pairs = pd.DataFrame(rows)
    node_df, out = smooth_point_increments(pairs, w, g, tau, sigma_r)

    # Independent dense covariance-domain Gaussian conditioning check
    nodes = pd.DatetimeIndex(node_df.time_utc)
    td = (nodes - nodes[0]).total_seconds().to_numpy(float) / 86400.0
    prior_nodes = g * w.reindex(nodes).to_numpy(float)
    sigma0 = (sigma_r ** 2) * np.exp(-np.abs(td[:, None] - td[None, :]) / tau)
    i = nodes.get_indexer(pairs.t1)
    j = nodes.get_indexer(pairs.t2)
    d_mat = np.zeros((len(pairs), len(nodes)))
    d_mat[np.arange(len(pairs)), i] = -1.0
    d_mat[np.arange(len(pairs)), j] = 1.0
    r_mat = np.diag(pairs.sigma_vert_mm.to_numpy(float) ** 2)
    s_yy = d_mat @ sigma0 @ d_mat.T + r_mat
    kalman = sigma0 @ d_mat.T @ np.linalg.inv(s_yy)
    res_obs = pairs.y_vert_mm.to_numpy(float) - (d_mat @ prior_nodes)
    h_dense = prior_nodes + kalman @ res_obs
    cov_dense = sigma0 - kalman @ d_mat @ sigma0
    inc_dense = d_mat @ h_dense
    inc_sd_dense = np.sqrt(np.diag(d_mat @ cov_dense @ d_mat.T))

    np.testing.assert_allclose(node_df.h_mm.to_numpy(), h_dense, atol=1e-9)
    np.testing.assert_allclose(node_df.h_sd_mm.to_numpy(), np.sqrt(np.diag(cov_dense)), atol=1e-9)
    np.testing.assert_allclose(out["increment_mm"], inc_dense, atol=1e-9)
    np.testing.assert_allclose(out["increment_sd_mm"], inc_sd_dense, atol=1e-9)

    asc = pairs.track == "ascending"
    rmse_chain_asc = np.sqrt(np.mean((pairs.loc[asc, "y_vert_mm"] - pairs.loc[asc, "truth_inc_mm"]) ** 2))
    rmse_smooth_asc = np.sqrt(np.mean((out["increment_mm"][asc] - pairs.loc[asc, "truth_inc_mm"]) ** 2))
    assert rmse_smooth_asc < rmse_chain_asc


def test_paired_temporal_intervals_equal_year_vs_pooled_and_joint_blocks():
    rows = []
    # 2021: 20 pairs with comparator error 10 mm, candidate_big error 5 mm, candidate_small error 9.5 mm
    # 2025: 40 pairs with comparator error 20 mm, candidate_big error 10 mm, candidate_small error 19 mm
    for year, n_pairs, e_comp, e_big, e_small in (
        (2021, 20, 10.0, 5.0, 9.5),
        (2025, 40, 20.0, 10.0, 19.0),
    ):
        starts = pd.date_range(f"{year}-01-05", periods=n_pairs, freq="7D", tz="UTC")
        for track in ("ascending", "descending"):
            for t1 in starts:
                rows.append(
                    {
                        "track": track,
                        "year": year,
                        "t1": t1,
                        "truth_eligible": True,
                        "truth_inc_mm": 0.0,
                        "chain": e_comp,
                        "cand_big": e_big,
                        "cand_small": e_small,
                    }
                )
    df = pd.DataFrame(rows)
    eq, draws_eq = paired_temporal_intervals(
        df, [2021, 2025], ["cand_big", "cand_small"], ["chain"], draws=120, seed=1729, pool_years=False
    )
    pooled, _ = paired_temporal_intervals(
        df, [2021, 2025], ["cand_big"], ["chain"], draws=120, seed=1729, pool_years=True
    )

    big_asc = eq[(eq.track == "ascending") & (eq.candidate == "cand_big")].iloc[0]
    small_asc = eq[(eq.track == "ascending") & (eq.candidate == "cand_small")].iloc[0]
    assert big_asc.rmse_comparator_mm == pytest.approx(np.sqrt((100.0 + 400.0) / 2.0))
    assert big_asc.rmse_candidate_mm == pytest.approx(np.sqrt((25.0 + 100.0) / 2.0))
    assert bool(big_asc.material_gain) is True
    assert bool(small_asc.material_gain) is False  # 5% relative gain < 10% threshold

    pool_asc = pooled[pooled.track == "ascending"].iloc[0]
    assert pool_asc.rmse_comparator_mm == pytest.approx(np.sqrt((20 * 100.0 + 40 * 400.0) / 60.0))

    # Identical tracks must receive identical bootstrap draws
    piv = draws_eq[draws_eq.candidate == "cand_big"].pivot(index="draw", columns="track", values="gain_mm")
    np.testing.assert_allclose(piv["ascending"], piv["descending"], atol=1e-12)

    # Insufficient support in one year fails equal_year_mse but passes pooled when total >= min_pairs
    sparse = df[~((df.year == 2021) & (df.t1 > pd.Timestamp("2021-03-15T00:00:00Z")))].copy()
    eq_sparse, _ = paired_temporal_intervals(
        sparse, [2021, 2025], ["cand_big"], ["chain"], draws=40, min_pairs=20, pool_years=False
    )
    pool_sparse, _ = paired_temporal_intervals(
        sparse, [2021, 2025], ["cand_big"], ["chain"], draws=40, min_pairs=20, pool_years=True
    )
    assert eq_sparse.iloc[0].status == "insufficient pair support"
    assert pool_sparse.iloc[0].status == "scorable"
