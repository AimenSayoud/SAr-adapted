"""Known spatial exclusion, scale and physical-prior examples; no field values."""
import numpy as np
import pandas as pd
import pytest

from insar_wetlands.spatial_raft import (
    aggregate,
    excluded_cells,
    fit_shape,
    geometric_masks,
    reconstruct,
    referenced_observations,
)


def grid():
    row, col = np.indices((30, 30))
    mat = (row >= 5) & (row < 25) & (col >= 5) & (col < 25)
    return pd.DataFrame({"row": row.ravel(), "col": col.ravel(), "zone": mat.ravel().astype(int),
                         "block": (row // 5 * 6 + col // 5).ravel(), "hard": (row == 0).ravel().astype(int),
                         "stable": (~mat).ravel().astype(int)})


def test_full_block_and_buffer_are_excluded_even_for_a_single_mat_pixel():
    p = grid()
    target = p.row.eq(6) & p.col.eq(6)
    e = excluded_cells(p.row, p.col, target, buffer=1)
    assert e.sum() == 49
    assert e[(p.row == 4) & (p.col == 4)].all()
    assert not e[(p.row == 3) & (p.col == 4)].any()
    masks = geometric_masks(p, 7, 2)
    assert not (masks["excluded"] & (masks["mat"] | masks["hard"] | masks["stable"])).any()


def test_withheld_values_cannot_change_shape_or_common_aggregate():
    p = grid()
    masks = geometric_masks(p, 14, 1)
    z = (p.row.to_numpy(float) - 15) / 8
    zref = np.median(z[masks["mat"]])
    common = np.linspace(-4, 6, 30)
    y = common[:, None] * (1 + .2 * (z - zref))
    a = fit_shape(y, z, masks["mat"], z[p.zone == 1])
    assert a["b"] == pytest.approx(.2)
    y[:, masks["excluded"]] += 1e9
    b = fit_shape(y, z, masks["mat"], z[p.zone == 1])
    assert a == b
    np.testing.assert_allclose(aggregate(y, masks["mat"])[0], common)


def test_uniform_shape_is_recovered_without_forcing_a_positive_gradient():
    p = grid()
    mask = p.zone.eq(1).to_numpy()
    z = (p.row.to_numpy(float) - 15) / 8
    y = np.broadcast_to(np.arange(30.)[:, None], (30, len(p))).copy()
    assert fit_shape(y, z, mask, z[mask])["b"] == 0
    y = np.arange(30.)[:, None] * (1 - .1 * (z - np.median(z[mask])))
    assert fit_shape(y, z, mask, z[mask])["b"] == pytest.approx(-.1)


def test_extreme_shape_records_boundary_hit_and_respects_scale_floor():
    p = grid(); mask = p.zone.eq(1).to_numpy()
    z = (p.row.to_numpy(float) - 15) / 8
    y = np.arange(30.)[:, None] * (1 + 5 * (z - np.median(z[mask])))
    fit = fit_shape(y, z, mask, z[mask])
    assert fit["boundary_hit"]
    assert np.min(1 + fit["b"] * (z[mask] - fit["z_ref"])) >= .01 - 1e-12


def test_reference_uses_only_allowed_valid_targets():
    unw = np.zeros((2, 6)); unw[:, 3:] = 1.
    hard = np.array([True, True, True, False, False, False])
    cc = np.ones_like(unw)
    los, vertical, ref = referenced_observations(unw, np.full_like(unw, .8), cc, hard, 50.)
    np.testing.assert_allclose(ref, 0.)
    np.testing.assert_allclose(vertical[:, 3:], -50 / (4 * np.pi * .8))
    cc[0, 0] = 0
    los, _, _ = referenced_observations(unw, np.full_like(unw, .8), cc, hard, 50.)
    assert np.isnan(los[0]).all()


def test_physical_p6_calibration_is_the_same_after_scale_conversion():
    t = pd.date_range("2021-05-01", periods=10, freq="6D", tz="UTC")
    pairs = pd.DataFrame({"t1": t[:-1], "t2": t[1:]})
    driver = pd.Series(np.arange(10.), index=t)
    r = reconstruct(pairs, np.full(9, 2 / 1.3), np.ones(9), driver, 2., 10., 3., a_p6=1.3)
    np.testing.assert_allclose(r["increment"] * 1.3, 2., atol=1e-12)
    np.testing.assert_allclose(r["prior_increment"] * 1.3, 2., atol=1e-12)
