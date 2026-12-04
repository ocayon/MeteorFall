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


def test_light_is_the_drag_work_not_gravity_work():
    """A slow, shallow, high entry, where gravity adds about as much kinetic energy as the thin air takes: the power
    must still be tau times the work of the air (drag and ablation), rho K m^(2/3) v^3 (Gamma + sigma v^2 / 2),
    not of the full equations of motion (issue #10)."""
    from datetime import datetime

    from meteorfall.dynamics import drag_factor
    from meteorfall.constants import GAMMA_AIR, R_AIR
    from meteorfall.geodesy import geodetic_height

    # 12 km/s, 100 km to 60 km over about 450 km of ground: about 5 deg below the horizontal.
    observation = mf.FallObservation("shallow", datetime(2024, 1, 1), 50.0, 0.0, 100.0e3, 50.0, 6.3, 60.0e3,
                                     12000.0, 0.0)
    heights = np.arange(0.0, 150001.0, 500.0)
    atmosphere = mf.AtmosphereTable(0.0, 500.0, np.log([us76_density(h) for h in heights]),
                                    [us76_temperature(h) for h in heights])
    wind = mf.WindProfile.calm()
    k, sigma = 0.0046, 4e-9
    body = mf.MeteoroidProperties(10.0, k, sigma, 3400.0, math.inf, 0.25)
    settings = IntegrationSettings(record_tracks=True)
    result = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(0), settings)
    dynamics = FragmentDynamics(body, atmosphere, wind, observation.ground_height_m, settings)
    curve = model_light_curve(result, dynamics, atmosphere, time_step_s=0.01)
    record = result.records[0]
    high = (curve.height_m > 85.0e3) & (curve.time_s <= record.luminous_until_s)
    assert high.sum() > 50
    assert np.all(curve.bodies_w[high] > 0.0)  # the full equations gave no light at all up here
    states = record.track.states(curve.time_s[high])
    expected = []
    for state in states.T:
        h = geodetic_height(*state[:3])
        v = float(np.linalg.norm(state[3:6]))
        m = float(state[6])
        mach = v / math.sqrt(GAMMA_AIR * R_AIR * atmosphere.temperature_at(h))
        work = atmosphere.density(h) * k * m ** (2.0 / 3.0) * v**3 * (drag_factor(mach) + 0.5 * sigma * v**2)
        expected.append(luminous_efficiency(v, m) * work)
    assert curve.bodies_w[high] == pytest.approx(np.array(expected), rel=1e-6)
