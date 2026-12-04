"""Fitting the releases of mass to a light curve; the light curve averaged over an exposure."""

from dataclasses import replace

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.dynamics import FragmentDynamics
from meteorfall.lightcurve import model_light_curve
from meteorfall.lightcurve_fit import (
    FIT_SETTINGS,
    LightCurveModel,
    dust_releases,
    fit_light_curve,
    fit_releases,
    released_masses,
)


def test_exposure_spreads_the_light_but_keeps_its_energy(observation, atmosphere, wind):
    properties = mf.hamburg_2018_calibrated()
    result = mf.simulate_fall(observation, properties, atmosphere, wind, mf.NumpyRandomSource(4), FIT_SETTINGS)
    dynamics = FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m, FIT_SETTINGS)
    point = model_light_curve(result, dynamics, atmosphere, time_step_s=0.002)
    frame = model_light_curve(result, dynamics, atmosphere, time_step_s=0.002, exposure_s=0.04)
    # 2 ms samples of a 50 ms flare miss up to dt/tau = 4 % of its energy, depending on where the flare
    # starts on the grid; the reference for the dust energy is sampled ten times finer
    fine = model_light_curve(result, dynamics, atmosphere, time_step_s=0.0002)
    assert 0.002 * np.sum(frame.dust_w) == pytest.approx(0.0002 * np.sum(fine.dust_w), rel=0.005)
    assert np.sum(frame.bodies_w) == pytest.approx(np.sum(point.bodies_w), rel=0.01)
    assert frame.dust_w.max() < point.dust_w.max()


def test_released_masses_follow_the_main_body():
    assert released_masses(100.0, [0.5, 0.5, 1.0]) == pytest.approx([50.0, 25.0, 25.0])


@pytest.fixture(scope="module")
def novo_mesto_model() -> LightCurveModel:
    case = mf.load_case("novo_mesto_2020")
    observation = case.observation
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    density = 3400.0
    meteoroid = mf.MeteoroidProperties(500.0, 0.8 * density ** (-2.0 / 3.0), 5e-9, density, np.inf, 0.25)
    return LightCurveModel(observation, meteoroid, atmosphere, case.winds("era5")[0])


def test_release_heights_must_descend(novo_mesto_model):
    with pytest.raises(ValueError, match="descend"):
        fit_light_curve(novo_mesto_model, np.array([40e3]), np.array([-10.0]), np.array([30e3, 40e3]), 100.0)


def test_fit_recovers_the_releases_of_a_synthetic_light_curve(novo_mesto_model):
    true_heights, true_fractions = np.array([47.3e3, 34.6e3]), np.array([0.1, 0.8])
    heights = np.arange(62e3, 24e3, -250.0)
    truth = replace(novo_mesto_model.meteoroid, mass_kg=500.0, events=dust_releases(true_heights, true_fractions))
    magnitudes = novo_mesto_model.magnitudes(truth, heights)

    grid_fit, event_fit = fit_releases(novo_mesto_model, heights, magnitudes, mass_guess_kg=150.0,
                                       grid_step_m=2000.0, workers=2)  # fmt: skip
    assert event_fit.rms_mag < 0.05 < grid_fit.rms_mag  # the grid alone misses the off-grid heights
    assert event_fit.mass_kg == pytest.approx(500.0, rel=0.03)
    largest = np.sort(np.argsort(event_fit.released_mass_kg)[-2:])
    assert event_fit.release_heights_m[largest] == pytest.approx(true_heights, abs=100.0)
    assert event_fit.release_fractions[largest] == pytest.approx(true_fractions, abs=0.03)
