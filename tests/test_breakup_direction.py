"""Breakups fire only as the pressure rises through the strength or the height falls through the trigger (#11).

A fragment born already past its threshold breaks at once, in both solvers, instead of flying on until the
pressure falls back through its strength (which broke it late, kilometres lower).
"""

import math

import numpy as np
import pytest

from meteorfall.dynamics import FragmentDynamics, IntegrationSettings
from meteorfall.fragmentation import Fragment
from meteorfall.geodesy import geodetic_height
from meteorfall.integrator import CompiledFragmentModel
from meteorfall.simulation import Outcome, integrate_fragment, integrate_fragment_compiled

SETTINGS = IntegrationSettings()


@pytest.fixture(scope="module")
def solvers(observation, properties, atmosphere, wind):
    compiled = CompiledFragmentModel.build(properties, atmosphere, wind, observation.ground_height_m,
                                           SETTINGS.relative_tolerance, SETTINGS.absolute_tolerance,
                                           SETTINGS.max_flight_time_s, SETTINGS.min_fragment_mass_kg, None,
                                           SETTINGS.luminous_speed_m_s)  # fmt: skip
    reference = FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m,
                                 IntegrationSettings(solver="scipy"))  # fmt: skip
    return {"numba": lambda f: integrate_fragment_compiled(f, compiled),
            "scipy": lambda f: integrate_fragment(f, reference)}  # fmt: skip


@pytest.fixture(scope="module")
def low_state(observation, solvers):
    """A 10 kg body flown unbroken down to about 40 km, where its dynamic pressure is near its peak."""
    start = Fragment("1", 0.0, observation.initial_state(10.0), math.inf, trigger_height_m=40e3)
    record = solvers["numba"](start)
    assert record.outcome is Outcome.BREAKUP and geodetic_height(*record.end_state[:3]) == pytest.approx(40e3)
    return record.end_time_s, record.end_state


@pytest.mark.parametrize("solver", ["numba", "scipy"])
def test_fragment_born_past_its_strength_breaks_at_once(solver, solvers, properties, atmosphere, wind, observation,
                                                        low_state):  # fmt: skip
    time_s, state = low_state
    q = FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m).dynamic_pressure(state)
    record = solvers[solver](Fragment("11", time_s, state, 0.9 * q))
    assert record.outcome is Outcome.BREAKUP and record.n_steps == 0
    assert record.end_time_s == time_s and np.array_equal(record.end_state, state)


@pytest.mark.parametrize("solver", ["numba", "scipy"])
def test_fragment_born_below_its_trigger_height_breaks_at_once(solver, solvers, low_state):
    time_s, state = low_state
    record = solvers[solver](Fragment("11", time_s, state, math.inf, trigger_height_m=45e3))
    assert record.outcome is Outcome.BREAKUP and record.n_steps == 0 and record.end_time_s == time_s


@pytest.mark.parametrize("solver", ["numba", "scipy"])
def test_rising_pressure_still_breaks_where_it_reaches_the_strength(solver, solvers, properties, atmosphere, wind,
                                                                    observation, low_state):  # fmt: skip
    dynamics = FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m)
    q_low = dynamics.dynamic_pressure(low_state[1])
    record = solvers[solver](Fragment("1", 0.0, observation.initial_state(10.0), 0.5 * q_low))
    assert record.outcome is Outcome.BREAKUP and record.n_steps > 0
    assert dynamics.dynamic_pressure(record.end_state) == pytest.approx(0.5 * q_low, rel=1e-6)
    assert geodetic_height(*record.end_state[:3]) > 40e3  # on the way down, before the pressure peaks
