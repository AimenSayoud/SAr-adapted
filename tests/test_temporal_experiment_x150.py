"""Synthetic tests for X-150 experiment orchestration helpers."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from insar_wetlands.scoring import Protocol

spec = importlib.util.spec_from_file_location(
    "x150_test",
    Path(__file__).resolve().parents[1] / "experiments/temporal_fusion_x150.py",
)
X = importlib.util.module_from_spec(spec)
spec.loader.exec_module(X)
SMOOTHER_CANDIDATES = X.SMOOTHER_CANDIDATES
compute_posterior_coverage = X.compute_posterior_coverage
run_regime_year = X.run_regime_year


def test_run_regime_year_preserves_original_pair_index_for_detectability_mapping():
    idx = pd.date_range("2021-01-01", "2022-12-31", freq="D", tz="UTC")
    w = pd.Series(np.linspace(-20.0, -10.0, len(idx)), index=idx)

    rows = []
    # Put 2021 rows first (indices 0..3) with low detectability and 2022 rows after (indices 4..7) with high detectability
    for year, p_det in ((2021, 0.05), (2022, 0.95)):
        acqs = pd.date_range(f"{year}-05-01", periods=5, freq="12D", tz="UTC")
        for k, (t1, t2) in enumerate(zip(acqs[:-1], acqs[1:])):
            rows.append(
                {
                    "track": "ascending",
                    "pair": f"{year}_{k}",
                    "t1": t1,
                    "t2": t2,
                    "year": year,
                    "same_year": True,
                    "revisit_days": 12,
                    "is_consecutive_acq": True,
                    "state_valid": True,
                    "radar_valid": True,
                    "conncomp_positive": True,
                    "truth_eligible": True,
                    "wet": False,
                    "coh_3x3": 0.7,
                    "los_u_pair": 0.78,
                    "y_vert_mm": 1.0,
                    "truth_inc_mm": 1.0,
                    "expected_p": p_det,
                }
            )
    all_pairs = pd.DataFrame(rows)
    p_series = pd.Series(all_pairs.expected_p.to_numpy(float), index=all_pairs.index)
    fold_info = {
        "surface": {"g_mm_per_cm": 1.5, "tau_days": 20.0, "sigma_r_mm": 4.0},
        "zero_hydro_ou": {"g_mm_per_cm": 0.0, "tau_days": 20.0, "sigma_r_mm": 4.0},
        "driver_logger": w,
        "driver_sim": w,
        "p_detect_hydro": p_series,
        "p_detect_no_hydro": p_series,
        "p_detect_weather": p_series,
    }
    noise_year = {
        6: {"False": {"looks": 10.0, "floor_mm": 1.0}, "True": {"looks": 10.0, "floor_mm": 1.0}},
        12: {"False": {"looks": 10.0, "floor_mm": 1.0}, "True": {"looks": 10.0, "floor_mm": 1.0}},
    }
    sub_2022, nodes_2022 = run_regime_year(
        all_pairs, 2022, fold_info, noise_year, regime="fixed_revisit"
    )
    np.testing.assert_allclose(sub_2022.p_detect_hydro.to_numpy(), 0.95)
    assert len(nodes_2022) == 5 * len(SMOOTHER_CANDIDATES)


def test_compute_posterior_coverage_known_answers():
    t_hourly = pd.date_range("2021-05-01", "2021-06-30", freq="h", tz="UTC")
    truth = pd.DataFrame(
        {
            "laser_surface_cm": np.zeros(len(t_hourly)),
            "laser_ok": True,
        },
        index=t_hourly,
    )
    acqs = pd.date_range("2021-05-02", periods=6, freq="6D", tz="UTC")
    pair_rows = []
    for k, (t1, t2) in enumerate(zip(acqs[:-1], acqs[1:])):
        row = {
            "regime": "fixed_revisit",
            "year": 2021,
            "track": "ascending",
            "t1": t1,
            "t2": t2,
            "truth_eligible_regime": True,
            "truth_inc_mm": 0.0,
        }
        # First 4 pairs within 1 SD (error 0.5, sd 1.0), 5th pair between 1 and 2 SD (error 1.5, sd 1.0)
        err = 0.5 if k < 4 else 1.5
        for cand in SMOOTHER_CANDIDATES:
            row[cand] = err
            row[f"{cand}_sd_mm"] = 1.0
        pair_rows.append(row)
    pair_df = pd.DataFrame(pair_rows)

    node_rows = []
    for cand in SMOOTHER_CANDIDATES:
        for t in acqs:
            node_rows.append(
                {
                    "regime": "fixed_revisit",
                    "year": 2021,
                    "candidate": cand,
                    "time_utc": t,
                    "h_mm": 0.0,
                    "h_sd_mm": 2.0,
                    "prior_mm": 0.0,
                    "r_mm": 0.0,
                }
            )
    node_df = pd.DataFrame(node_rows)
    protocol = Protocol()
    cov = compute_posterior_coverage(pair_df, node_df, truth, protocol, [])
    inc_cov = cov[(cov.quantity == "pair_increment") & (cov.candidate == "v3_point_smoother")].iloc[0]
    lev_cov = cov[(cov.quantity == "demeaned_segment_level") & (cov.candidate == "v3_point_smoother")].iloc[0]
    assert inc_cov.within_1sd == 0.8
    assert inc_cov.within_2sd == 1.0
    assert lev_cov.within_1sd == 1.0
    assert lev_cov.n == 6
