"""Light curve of a simulated fall: luminous efficiencies and energy bookkeeping."""

import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.atmosphere import us76_density, us76_temperature
from meteorfall.dynamics import FragmentDynamics, IntegrationSettings
from meteorfall.lightcurve import absolute_magnitude, luminous_efficiency, model_light_curve


def test_efficiencies_match_the_papers():
    # Borovička et al. (2020): 2.5 % for small fragments and 5 % for bodies over 1 kg at 15 km/s
    assert 100 * luminous_efficiency(15e3, 1e-3) == pytest.approx(2.5, abs=0.1)
    assert 100 * luminous_efficiency(15e3, 1000.0) == pytest.approx(5.0, abs=0.1)
    # Ceplecha & ReVelle (2005) intrinsic efficiency is several times lower
    assert luminous_efficiency(15e3, 1000.0, model="ceplecha_revelle2005") < 0.25 * luminous_efficiency(15e3, 1000.0)
    assert absolute_magnitude(1500.0) == pytest.approx(0.0)
    assert absolute_magnitude(1500.0 * 100.0) == pytest.approx(-5.0)
    with pytest.raises(ValueError):
        luminous_efficiency(15e3, 1.0, model="unknown")


def test_radiated_energy_is_tau_times_the_kinetic_energy_lost():
    case = mf.load_case("hamburg_2018")
    observation = case.observation
    heights = np.arange(0.0, 150001.0, 500.0)
    atmosphere = mf.AtmosphereTable(0.0, 500.0, np.log([us76_density(h) for h in heights]), [us76_temperature(h) for h in heights])
    wind = mf.WindProfile.calm()
    body = mf.MeteoroidProperties(10.0, 0.0046, 4e-9, 3400.0, math.inf, 0.25)  # no events, never breaks
    settings = IntegrationSettings(record_tracks=True)
    result = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(0), settings)
    dynamics = FragmentDynamics(body, atmosphere, wind, observation.ground_height_m, settings)
    curve = model_light_curve(result, dynamics, atmosphere, time_step_s=0.002)
    radiated = float(np.sum(curve.total_w) * 0.002)
    assert curve.dust_w.max() == 0.0
    start_energy = 0.5 * body.mass_kg * observation.entry_speed_m_s**2
    end_energy = 0.5 * 3.0 * 3000.0**2  # an upper bound on what is left when it stops glowing
    lost = start_energy - end_energy
    tau_low, tau_high = luminous_efficiency(3000.0, 1.0), luminous_efficiency(observation.entry_speed_m_s, 10.0)
    assert tau_low * 0.5 * lost < radiated < tau_high * lost
