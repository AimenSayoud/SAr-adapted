"""Verify the combined temporal-fusion and spatial-edge synthetic demonstration."""
from __future__ import annotations

import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("synthetic_temporal_spatial", REPO / "examples/synthetic_temporal_spatial.py")
demo = importlib.util.module_from_spec(SPEC)
assert SPEC is not None and SPEC.loader is not None
SPEC.loader.exec_module(demo)


def test_combined_temporal_and_spatial_synthetic_recovery():
    bundle = demo.run_synthetic_bundle()
    t = bundle["temporal"]
    assert t["training_water_years"] == [2021]
    assert 1.2 < t["g_recovered"] < 2.0
    assert t["water_corr"] > 0.99
    assert t["max_dense_smoother_diff_mm"] < 1e-11

    comp = t["comparisons"]
    v3_vs_chain = comp[(comp.comparator == "chain") & (comp.candidate == "v3_point_smoother")]
    assert len(v3_vs_chain) == 2
    assert v3_vs_chain["material_gain"].all()
    assert (v3_vs_chain["rmse_candidate_mm"] < 1.5).all()

    ablation_vs_v3 = comp[comp.comparator == "v3_point_smoother"]
    assert (ablation_vs_v3["gain_mm"] < 0).all()

    pos = bundle["spatial_edge_planted"]
    assert 0.38 < pos["transect_b_depth"] < 0.52
    assert pos["transect_ci_low"] > 0.35
    assert 0.38 < pos["spatial_b_mean"] < 0.50
    assert pos["material_gain"] is True
    assert pos["gain_mm"] > 0.08

    null = bundle["spatial_uniform_null"]
    assert abs(null["transect_b_depth"]) < 0.03
    assert null["transect_ci_low"] < 0.0 < null["transect_ci_high"]
    assert abs(null["spatial_b_mean"]) < 0.03
    assert null["material_gain"] is False
    assert abs(null["gain_mm"]) < 0.01
