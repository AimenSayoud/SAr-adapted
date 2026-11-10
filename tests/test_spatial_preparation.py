"""Regression: a RangeIndex interval mask must not erase daily UTC truth."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from insar_wetlands.scoring import Protocol

spec = importlib.util.spec_from_file_location(
    "x149_prep_test", Path(__file__).resolve().parents[1] / "experiments/publication_spatial_prepare_x149.py")
P = importlib.util.module_from_spec(spec)
spec.loader.exec_module(P)


def test_daily_flags_remain_aligned_across_a_filled_interval(monkeypatch, tmp_path):
    t = pd.date_range("2021-05-01", "2021-05-20T23:00", freq="h", tz="UTC")
    site = pd.DataFrame({"wtd_P6_cm": -3., "censored_P6": False,
                         "om_era5_precipitation": 0., "om_era5_land_temperature_2m": 15.}, index=t)
    truth = pd.DataFrame({"laser_ok": True, "laser_surface_cm": np.arange(len(t)) / 100.}, index=t)
    monkeypatch.setattr(P, "read_hourly", lambda path: truth.copy() if "truth_" in str(path) else site.copy())
    plots = pd.DataFrame({"plot": ["P6"], "E": [500000.], "N": [5000000.]})
    monkeypatch.setattr(P.pd, "read_csv", lambda *a, **kw: plots.copy())
    start = pd.Timestamp("2021-05-10T00:00Z"); end = pd.Timestamp("2021-05-11T23:59Z")
    d, _ = P.daily_inputs(tmp_path, Protocol(), [(start, end)])
    assert d.loc["2021-05-05", "laser_valid"]
    assert not d.loc["2021-05-10", "laser_valid"]
    assert not d.loc["2021-05-11", "laser_valid"]
    assert d.loc["2021-05-15", "laser_valid"]
    assert d.loc["2021-05-05", "segment"] != d.loc["2021-05-15", "segment"]
    assert d.loc["2021-05-05", "laser_mm"] > 0
