"""Synthetic known answers and failure boundaries, without field values."""
import numpy as np
import pandas as pd
import pytest

from insar_wetlands.transect_response import (
    boolean_flags,
    calendar_blocks,
    common_support,
    fit_response,
    hourly_values,
    joint_bootstrap,
    strict_mean,
)


def planted(gradient=2., noise=0., tracks=("a", "b")):
    rng = np.random.default_rng(4)
    rows = []
    for track in tracks:
        for k, t in enumerate(pd.date_range("2021-01-01", periods=40, freq="6D", tz="UTC")):
            shared = rng.normal()
            for i, unit in enumerate(("edge", "middle", "inner")):
                z = i - 1.
                dw = shared + rng.normal(scale=.5)
                rows.append({"track": track, "pair": str(k), "t1": t, "unit": unit,
                             "z": z, "dwtd_cm": dw, "eligible": True,
                             "radar_mm": i + (3. + gradient * z) * dw + rng.normal(scale=noise)})
    return pd.DataFrame(rows)


def test_gradient_and_common_response_null_have_known_answers():
    units = ["edge", "middle", "inner"]
    fit = fit_response(planted(), units)
    assert fit["b0"] == pytest.approx(3.)
    assert fit["b_depth"] == pytest.approx(2.)
    assert fit["rmse_mm"] == pytest.approx(0., abs=1e-12)
    assert fit["uniform_response_rmse_mm"] > 0
    fit = fit_response(planted(gradient=0), units)
    assert fit["b_depth"] == pytest.approx(0., abs=1e-12)
    assert fit["uniform_response_rmse_mm"] == pytest.approx(0., abs=1e-12)


def test_block_multiplicities_are_exactly_duplicate_row_resampling():
    p = planted(noise=.5, tracks=("a",))
    weights = np.where(p.pair.astype(int) % 3 == 0, 2, 1)
    a = fit_response(p, ["edge", "middle", "inner"], weights)
    b = fit_response(p.iloc[np.repeat(np.arange(len(p)), weights)], ["edge", "middle", "inner"])
    for key in a:
        assert a[key] == pytest.approx(b[key], abs=1e-12)


def test_joint_blocks_recover_gradient_on_both_tracks_reproducibly():
    p = planted(noise=.1)
    kwargs = dict(units=["edge", "middle", "inner"], draws=80, seed=1729)
    a, slopes, samples = joint_bootstrap(p, **kwargs)
    b, _, samples2 = joint_bootstrap(p, **kwargs)
    pd.testing.assert_frame_equal(a, b)
    pd.testing.assert_frame_equal(samples, samples2)
    assert (a.ci_low > 0).all() and (a.ci_high > a.ci_low).all()
    assert a.valid_draws.eq(80).all()
    assert len(slopes) == 6


def test_same_resampling_preserves_identical_tracks():
    p = planted(noise=.3, tracks=("a",))
    p = pd.concat([p, p.assign(track="b")], ignore_index=True)
    _, _, s = joint_bootstrap(p, ["edge", "middle", "inner"], draws=50)
    x = s.pivot(index="draw", columns="track", values="b_depth")
    np.testing.assert_allclose(x.a, x.b, atol=1e-12)


def test_uncensored_adjacent_hours_only_and_exact_timestamp():
    t = pd.date_range("2021-01-01", periods=5, freq="h", tz="UTC")
    values = pd.Series([0., 2., 4., np.nan, 8.], index=t)
    censored = pd.Series([False, False, True, False, False], index=t, dtype="boolean")
    query = t[:4] + pd.Timedelta("30min")
    out = hourly_values(values, censored, query)
    assert out[0] == 1
    assert np.isnan(out[1:]).all()
    assert hourly_values(values, censored, t[[0, 4]]).tolist() == [0., 8.]
    censored.iloc[0] = pd.NA
    assert np.isnan(hourly_values(values, censored, t[[0]])[0])


def test_missing_hour_cannot_be_bridged_and_malformed_flags_fail():
    t = pd.to_datetime(["2021-01-01T00:00Z", "2021-01-01T02:00Z"])
    x = pd.Series([0., 2.], index=t)
    qc = pd.Series(False, index=t)
    assert np.isnan(hourly_values(x, qc, pd.to_datetime(["2021-01-01T00:30Z"]))[0])
    flags = boolean_flags(pd.Series([True, "False", None]))
    assert flags.iloc[0] and not flags.iloc[1] and pd.isna(flags.iloc[2])
    with pytest.raises(ValueError, match="unrecognised"):
        boolean_flags(pd.Series(["unknown"]))


def test_shared_cell_needs_both_wells_and_counts_as_one_unit():
    np.testing.assert_allclose(strict_mean([[1., np.nan], [3., 4.]]), [2., np.nan], equal_nan=True)
    p = planted(tracks=("a",))
    p.loc[0, "eligible"] = False
    mask = common_support(p, ["edge", "middle", "inner"])
    assert not mask.iloc[:3].any() and mask.iloc[3:].all()
    with pytest.raises(ValueError, match="duplicate radar unit"):
        common_support(pd.concat([p, p.iloc[[0]]]), ["edge", "middle", "inner"])


def test_insufficient_support_is_not_silently_relaxed():
    p = planted(tracks=("a",))
    p = p[p.pair.astype(int) < 19]
    a, slopes, samples = joint_bootstrap(p, ["edge", "middle", "inner"], draws=20)
    assert a.iloc[0].status == "insufficient pairs"
    assert slopes.empty and samples.empty
    with pytest.raises(ValueError, match="rank-deficient"):
        fit_response(p.assign(dwtd_cm=1.), ["edge", "middle", "inner"])


def test_few_blocks_have_point_estimate_but_no_decisive_interval():
    p = planted(tracks=("a",))
    a, _, _ = joint_bootstrap(p, ["edge", "middle", "inner"], draws=30, days=100)
    assert a.iloc[0].status == "limited bootstrap support"
    assert np.isfinite(a.iloc[0].b_depth) and np.isnan(a.iloc[0].ci_low)
    t = pd.to_datetime(["2021-01-28T00:00Z", "2021-01-29T00:00Z"])
    assert calendar_blocks(t, 28, "2021-01-01T00:00Z").tolist() == [0, 1]


def test_empty_common_support_returns_without_fabricated_fit():
    p = planted().iloc[:0]
    tracks, slopes, draws = joint_bootstrap(p, ["edge", "middle", "inner"], draws=10)
    assert tracks.empty and slopes.empty and draws.empty
