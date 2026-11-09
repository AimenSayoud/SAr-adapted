"""Known-answer checks for new publication comparisons, without field data."""
import numpy as np
import pandas as pd
import pytest

from insar_wetlands import publication_scoring as P
from insar_wetlands.scoring import Protocol


def example():
    t = pd.date_range("2021-05-01", periods=6, freq="6D", tz="UTC")
    truth = pd.Series([0., 2., 5., 9., 14., 20.], index=t)
    quality = pd.Series(True, index=t, dtype="boolean")
    pairs = pd.DataFrame({"t1": t[:-1], "t2": t[1:], "a": np.diff(truth), "b": np.diff(truth)})
    return pairs, truth, quality


def test_missing_explicit_protocol_fails_instead_of_falling_back(tmp_path):
    with pytest.raises(FileNotFoundError, match="publication protocol"):
        P.load_protocol(tmp_path / "missing.yaml")


def test_perfect_increments_and_physical_accumulation():
    p, tr, qc = example()
    p["b"] *= .5
    out = P.score(p, tr, qc, Protocol(min_epochs=3), ["a", "b"], excluded_intervals=[])
    inc = out["increments"].set_index(["estimate", "support"])
    assert inc.loc[("a", "common"), "rmse_increments_mm"] == 0
    levels = out["levels"].query("view == 'connected span'").set_index("estimate")
    assert levels.loc["a", "net_change_error_mm"] == 0
    assert levels.loc["b", "net_change_error_mm"] == -10
    assert levels.loc["b", "rmse_level_mm"] > 0


def test_datum_break_cannot_be_hidden_by_centring_or_detrending():
    p, tr, qc = example()
    a, b = tr.index[2], tr.index[3]
    protocol = Protocol(datum_breaks=[(a, b)], min_epochs=2)
    tr.loc[b:] += 100
    out = P.score(p, tr, qc, protocol, ["a"], excluded_intervals=[])
    assert out["pairs"].excluded_interval.sum() == 3  # touching either boundary is excluded
    assert out["increments"].pairs.eq(2).all()
    assert len(out["levels"]) > 0
    assert out["levels"].net_change_error_mm.eq(0).all()
    assert all(not (r.start < a and r.end > b) for r in out["levels"].itertuples())


def test_disconnected_winter_has_no_numeric_estimate_or_error():
    t = pd.to_datetime(["2021-10-01", "2021-11-01", "2022-03-01", "2022-04-01"], utc=True)
    c = pd.DataFrame({"time": t, "seg": [0, 0, 1, 1], "truth": [0., 1., 100., 101.],
                      "est": [0., 1., 0., 1.]})
    w = P.winter_steps(c, Protocol()).iloc[0]
    assert w.truth_change_mm == 99
    assert not w.scorable and w.reason == "disconnected segment"
    assert np.isnan(w.estimate_change_mm) and np.isnan(w.difference_mm)


def test_connected_winter_retains_a_planted_step_error():
    t = pd.to_datetime(["2021-10-01", "2021-11-01", "2022-03-01", "2022-04-01"], utc=True)
    c = pd.DataFrame({"time": t, "seg": 0, "truth": [0., 1., 100., 101.],
                      "est": [0., 1., 93., 94.]})
    w = P.winter_steps(c, Protocol()).iloc[0]
    assert w.scorable and w.difference_mm == -7


def test_native_and_common_support_do_not_drop_failed_predictions_silently():
    p, tr, qc = example()
    p.loc[2, "b"] = np.nan
    out = P.score(p, tr, qc, Protocol(min_epochs=3), ["a", "b"], excluded_intervals=[])
    inc = out["increments"].set_index(["estimate", "support"])
    assert inc.loc[("a", "native"), "pairs"] == 5
    assert inc.loc[("b", "native"), "pairs"] == 4
    assert inc.loc[("a", "common"), "pairs"] == inc.loc[("b", "common"), "pairs"] == 4


def test_invalid_unknown_quality_and_filled_intervals_are_excluded():
    p, tr, qc = example()
    qc.iloc[0] = pd.NA
    qc.iloc[-1] = False
    interval = [(tr.index[2] + pd.Timedelta("1D"), tr.index[2] + pd.Timedelta("2D"))]
    out = P.audit_pairs(p, tr, qc, Protocol(), ["a"], excluded_intervals=interval)
    assert out.truth_qc_invalid.sum() == 2
    assert out.excluded_interval.sum() == 1
    assert out.truth_eligible.sum() == 2
    with pytest.raises(ValueError, match="quality must be boolean"):
        P.audit_pairs(p, tr, qc.astype("string"), Protocol(), ["a"], excluded_intervals=[])


def test_mixed_tracks_and_duplicate_radar_units_are_rejected():
    p, tr, qc = example()
    p["track"] = ["a", "b", "a", "b", "a"]
    with pytest.raises(ValueError, match="tracks separately"):
        P.audit_pairs(p, tr, qc, Protocol(), ["a"], excluded_intervals=[])
    p = p.drop(columns="track")
    with pytest.raises(ValueError, match="duplicate pairs"):
        P.audit_pairs(pd.concat([p, p]), tr, qc, Protocol(), ["a"], excluded_intervals=[])
