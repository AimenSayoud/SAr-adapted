import numpy as np
import pandas as pd
import pytest

from insar_wetlands.spatial_scores import paired_intervals, point_errors


def observations():
    rows = []
    for track in ("a", "b"):
        for year in (2021, 2025):
            for block in range(12):
                for k, t in enumerate(pd.date_range(f"{year}-05-01", periods=30, freq="6D", tz="UTC")):
                    rows.append({"track": track, "year": year, "block": block, "pair": str(k), "t1": t,
                                 "n_common": block + 1, "sse_uniform": 4. * (block + 1), "sse_edge": 1. * (block + 1)})
    return pd.DataFrame(rows)


def test_fixed_balancing_and_identical_track_draws_have_known_answer():
    rows, draws = paired_intervals(observations(), [2021, 2025], draws=50)
    np.testing.assert_allclose(rows.rmse_uniform_mm, 2.)
    np.testing.assert_allclose(rows.rmse_edge_mm, 1.)
    assert rows.material_gain.all()
    np.testing.assert_allclose(rows[["ci_low", "ci_high"]], 1.)
    pivot = draws.pivot(index="draw", columns="track", values="gain_mm")
    np.testing.assert_allclose(pivot.a, pivot.b)


def test_spatial_blocks_and_years_get_equal_weight_not_pixel_or_pair_counts():
    p = observations(); p = p[(p.track == "a") & p.block.isin([0, 1])].copy()
    p.loc[p.block == 0, "n_common"] = 100
    p.loc[p.block == 0, "sse_uniform"] = 400.
    p.loc[p.block == 1, "n_common"] = 1
    p.loc[p.block == 1, "sse_uniform"] = 100.
    r, _ = point_errors(p, [2021, 2025], min_blocks=2)
    assert r["rmse_uniform_mm"] == pytest.approx(np.sqrt(52.))


def test_no_gain_does_not_become_material_and_short_support_is_retained():
    p = observations(); p["sse_edge"] = p.sse_uniform
    rows, _ = paired_intervals(p, [2021, 2025], draws=20)
    assert not rows.material_gain.any()
    np.testing.assert_allclose(rows.gain_mm, 0.)
    p = p[p.block < 5]
    rows, draws = paired_intervals(p, [2021, 2025], draws=10)
    assert rows.status.eq("insufficient spatial support").all() and draws.empty
