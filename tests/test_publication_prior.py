"""Held-year perturbations cannot affect training parameters or proxy start."""
import numpy as np
import pandas as pd
import pytest

from insar_wetlands.publication_prior import fit_surface_prior, fit_water_driver


def series():
    t = pd.date_range("2020-01-01", "2023-12-31", freq="D", tz="UTC")
    rng = np.random.default_rng(19)
    rain = rng.exponential(2., len(t)); pet = np.ones(len(t))
    w = np.zeros(len(t)); w[0] = -10.
    for k in range(len(t) - 1):
        w[k + 1] = w[k] + .3 * rain[k] - .2 * pet[k] - .08 * w[k] - 1.
    laser = 3 * w + np.sin(np.arange(len(t)) / 10)
    return pd.DataFrame({"wtd_cm": w, "rain_mm": rain, "pet_mm": pet, "laser_mm": laser,
                         "laser_valid": True, "segment": t.year}, index=t)


def test_surface_fit_does_not_use_held_year_laser_or_water():
    d = series()
    a = fit_surface_prior(d, 2021)
    changed = d.copy(); changed.loc[changed.index.year == 2021, ["laser_mm", "wtd_cm"]] += 1e6
    assert fit_surface_prior(changed, 2021) == a
    assert a["g_mm_per_cm"] == pytest.approx(3., abs=.1)


def test_bucket_fit_floor_and_initialisation_do_not_use_held_water():
    d = series()
    _, simulation, a = fit_water_driver(d, 2021)
    changed = d.copy(); changed.loc[changed.index.year == 2021, "wtd_cm"] += 1e6
    _, simulation2, b = fit_water_driver(changed, 2021)
    assert a == b
    np.testing.assert_allclose(simulation, simulation2)
    assert 0 <= a["drainage"] <= 1
    assert a["rain"] >= 0 and a["pet"] >= 0


def test_training_shortage_has_no_pooled_fallback():
    d = series().iloc[:15]
    with pytest.raises(ValueError, match="insufficient"):
        fit_surface_prior(d, 2021)
    with pytest.raises(ValueError, match="insufficient"):
        fit_water_driver(d, 2021)
