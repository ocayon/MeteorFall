"""Elements to state vector and two-body propagation (visualisation helpers in kepler.py)."""

import math

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import meteorfall as mf
from meteorfall.constants import AU_KM, MU_SUN_KM3_S2
from meteorfall.kepler import (
    elements_to_state,
    mean_anomaly_from_true,
    orbital_period_s,
    positions_at_true_anomalies,
    propagate_two_body,
    solve_kepler_equation,
)

HAMBURG_LIKE = mf.KeplerianElements(
    semi_major_axis_km=2.73 * AU_KM,
    eccentricity=0.661,
    inclination_rad=math.radians(0.604),
    raan_rad=math.radians(296.421),
    argument_of_periapsis_rad=math.radians(211.65),
    true_anomaly_rad=math.radians(328.4),
)


def assert_same_elements(actual: mf.KeplerianElements, expected: mf.KeplerianElements) -> None:
    assert actual.semi_major_axis_km == pytest.approx(expected.semi_major_axis_km, rel=1e-10)
    assert actual.eccentricity == pytest.approx(expected.eccentricity, abs=1e-12)
    for name in ("inclination_rad", "raan_rad", "argument_of_periapsis_rad", "true_anomaly_rad"):
        difference = (getattr(actual, name) - getattr(expected, name) + math.pi) % (2.0 * math.pi) - math.pi
        assert difference == pytest.approx(0.0, abs=1e-9), name


@pytest.mark.parametrize(
    "elements",
    [
        HAMBURG_LIKE,
        mf.KeplerianElements(7000.0, 0.01, math.radians(98.0), math.radians(40.0), math.radians(300.0), math.radians(10.0)),
        mf.KeplerianElements(1.2 * AU_KM, 0.9, math.radians(150.0), math.radians(5.0), math.radians(95.0), math.radians(200.0)),
        mf.KeplerianElements(-20000.0, 1.5, math.radians(30.0), math.radians(120.0), math.radians(60.0), math.radians(-40.0)),
    ],
    ids=["hamburg", "leo", "retrograde-eccentric", "hyperbola"],
)
def test_elements_to_state_round_trip(elements):
    mu = 398600.0 if elements.semi_major_axis_km < 1e6 else MU_SUN_KM3_S2
    position, velocity = elements_to_state(elements, mu)
    assert_same_elements(mf.state_to_elements(position, velocity, mu), elements)


def test_state_round_trip_curtis_example_4_3():
    position = np.array([-6045.0, -3490.0, 2500.0])
    velocity = np.array([-3.457, 6.618, 2.533])
    back_position, back_velocity = elements_to_state(mf.state_to_elements(position, velocity, 398600.0), 398600.0)
    np.testing.assert_allclose(back_position, position, rtol=1e-12)
    np.testing.assert_allclose(back_velocity, velocity, rtol=1e-12)


def test_positions_at_true_anomalies_match_state():
    position, _ = elements_to_state(HAMBURG_LIKE, MU_SUN_KM3_S2)
    np.testing.assert_allclose(positions_at_true_anomalies(HAMBURG_LIKE, HAMBURG_LIKE.true_anomaly_rad)[0], position)


@pytest.mark.parametrize("eccentricity", [0.0, 0.3, 0.661, 0.95, 0.999])
def test_solve_kepler_equation(eccentricity):
    mean_anomaly = np.linspace(0.0, 2.0 * math.pi, 101, endpoint=False)
    eccentric_anomaly = solve_kepler_equation(mean_anomaly, eccentricity)
    np.testing.assert_allclose(eccentric_anomaly - eccentricity * np.sin(eccentric_anomaly), mean_anomaly, atol=1e-12)


def test_mean_anomaly_from_true_at_apsides():
    assert mean_anomaly_from_true(0.0, 0.5) == pytest.approx(0.0)
    assert mean_anomaly_from_true(math.pi, 0.5) == pytest.approx(math.pi)


def test_propagation_returns_to_the_epoch_position_after_one_period():
    position, _ = elements_to_state(HAMBURG_LIKE, MU_SUN_KM3_S2)
    period = orbital_period_s(HAMBURG_LIKE, MU_SUN_KM3_S2)
    propagated = propagate_two_body(HAMBURG_LIKE, MU_SUN_KM3_S2, np.array([0.0, -period, 2.0 * period]))
    np.testing.assert_allclose(propagated, np.tile(position, (3, 1)), rtol=1e-9)


def test_propagation_backwards_matches_two_body_integration():
    """Kepler's equation and a numerical two-body integration agree 600 days before the epoch."""
    position, velocity = elements_to_state(HAMBURG_LIKE, MU_SUN_KM3_S2)
    times = -np.linspace(0.0, 600.0, 7) * 86400.0

    def two_body(_, state):
        r = state[:3]
        return np.concatenate([state[3:], -MU_SUN_KM3_S2 * r / np.linalg.norm(r) ** 3])

    solution = solve_ivp(
        two_body, (0.0, times[-1]), np.concatenate([position, velocity]), t_eval=times, rtol=1e-12, atol=1e-6
    )
    np.testing.assert_allclose(
        propagate_two_body(HAMBURG_LIKE, MU_SUN_KM3_S2, times), solution.y[:3].T, rtol=0, atol=1.0
    )


def test_propagation_rejects_hyperbolic_orbits():
    hyperbola = mf.KeplerianElements(-20000.0, 1.5, 0.1, 0.2, 0.3, 0.4)
    with pytest.raises(ValueError):
        propagate_two_body(hyperbola, 398600.0, np.array([0.0]))
