"""The experiment's shared-cell and sensitivity plumbing on fabricated inputs."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

spec = importlib.util.spec_from_file_location(
    "x148_test", Path(__file__).resolve().parents[1] / "experiments/transect_response_x148.py")
X = importlib.util.module_from_spec(spec)
spec.loader.exec_module(X)


def observations():
    rows = []
    for pair in ("first", "second"):
        for i in range(1, 10):
            cell = min(i, 8)
            rows.append({"period_test": "primary_2021", "track": "a", "pair": pair,
                         "plot": f"P{i}", "row": cell, "col": 0, "unw_1x1": cell / 10,
                         "ref_hard_unw": .1, "ref_grassland_unw": .2, "los_u_pair": .8,
                         "depth_into_mat_m": cell * 40.,
                         **{f"dwtd_{s}": float(i) for s in (0, -56, -28, 28, 56)}})
    return pd.DataFrame(rows)


def test_collapse_keeps_one_radar_cell_and_two_well_requirement():
    p = observations()
    p.loc[(p["plot"] == "P9") & (p.pair == "second"), "dwtd_0"] = np.nan
    q = X.collapse_shared_cell(p)
    assert len(q) == 16 and set(q.unit) == set(X.UNITS)
    shared = q[q.unit == "P8+P9"].set_index("pair")
    assert shared.loc["first", "dwtd_0"] == 8.5
    assert np.isnan(shared.loc["second", "dwtd_0"])
    assert shared.loc["first", "dwtd_p8"] == 8 and shared.loc["first", "dwtd_p9"] == 9
    assert q.drop_duplicates("unit").z.mean() == pytest.approx(0., abs=1e-12)
    assert q.drop_duplicates("unit").z.std(ddof=0) == pytest.approx(1.)


def test_nonidentical_shared_radar_cell_fails():
    p = observations()
    p.loc[p["plot"] == "P9", "unw_1x1"] += .1
    with pytest.raises(ValueError, match="equivalence failed"):
        X.collapse_shared_cell(p)


def test_shift_and_unshifted_comparator_have_identical_eligibility():
    q = X.collapse_shared_cell(observations())
    q = q.assign(truth_eligible=True, platform_valid=True, radar_vertical_mm=1.,
                 radar_los_mm=.8, grassland_vertical_mm=1., off_boardwalk_mm=1., dry=True)
    q.loc[(q.unit == "P1") & (q.pair == "first"), "dwtd_28"] = np.nan
    case, _ = X.make_case(q, "shift_28")
    assert not case.loc[case.pair == "first", "common_support"].any()
    assert case.loc[case.pair == "second", "common_support"].all()
    assert len(case[case.common_support].assign(dwtd_cm=case.dwtd_0)) == 8
