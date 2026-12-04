"""Luminous end and light curve read from the records of the integration, against re-flying the fragments."""

from dataclasses import replace
import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import meteorfall as mf
from meteorfall.diagnostics import luminous_end
from meteorfall.dynamics import FragmentDynamics, IntegrationSettings
from meteorfall.geodesy import geodetic_height
from meteorfall.fragmentation import FragmentationEvent
from meteorfall.lightcurve import luminous_efficiency, model_light_curve

TRACKS = IntegrationSettings(record_tracks=True)
LUMINOUS_SPEED = TRACKS.luminous_speed_m_s


def _slowed(t, y):
    return np.linalg.norm(y[3:6]) - LUMINOUS_SPEED


_slowed.terminal, _slowed.direction = True, -1


def refly_crossing(record, dynamics):
    """Height where a record's own flight drops below the luminous speed, by integrating it again (NaN if not)."""
    solution = solve_ivp(dynamics.with_drag_factor(record.drag_factor).rhs, (record.start_time_s, record.end_time_s),
                         record.start_state, rtol=1e-10, atol=1e-8, events=_slowed)  # fmt: skip
    if len(solution.t_events[0]):
        return geodetic_height(*solution.y_events[0][0][:3])
    return math.nan


def parent_id(fragment_id: str) -> str:
    """Id of the fragment a fragment broke from (cascade: last digit; events: last bracket)."""
    return fragment_id[: fragment_id.rindex("[")] if fragment_id.endswith("]") else fragment_id[:-1]


def test_luminous_end_matches_re_flying_the_fragments(observation, atmosphere, wind):
    properties = mf.hamburg_2018_calibrated()
    result = mf.simulate_fall(observation, properties, atmosphere, wind, mf.NumpyRandomSource(4))
    dynamics = FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m)
    records = {r.fragment_id: r for r in result.records}
    end = luminous_end(result)
    assert len(end.fragment_heights_m) > 3
    for fragment_id, height in end.fragment_heights_m.items():
        record = records[fragment_id]
        while np.linalg.norm(record.start_state[3:6]) < LUMINOUS_SPEED:  # born dark: the ancestor that slowed down
            record = records[parent_id(record.fragment_id)]
        assert height == pytest.approx(refly_crossing(record, dynamics), abs=0.5)


def test_fragment_born_slow_takes_the_height_where_its_ancestor_slowed(observation, properties, atmosphere, wind):
    """Issue #15: a breakup below the luminous speed must not lower the luminous end to the breakup height."""
    body = replace(properties, mass_kg=20.0, strength_pa=1e15)
    unbroken = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(0))
    crossing = luminous_end(unbroken).height_m
    # a height-triggered event 3 km below where the body slows down; the fragments are born dark
    event = FragmentationEvent(math.inf, (0.0, 0.0), (0.5, 0.5), 4, terminal=True, height_m=crossing - 3e3)
    broken = mf.simulate_fall(observation, replace(body, events=(event,)), atmosphere, wind, mf.NumpyRandomSource(0))
    assert broken.records[0].outcome is mf.Outcome.BREAKUP
    end = luminous_end(broken, min_mass_kg=0.0)
    assert len(end.fragment_heights_m) == 4
    assert end.height_m == pytest.approx(crossing, abs=1e-6)


@pytest.mark.parametrize("solver", ["numba", "scipy"])
def test_crossing_and_track_agree_between_solvers(observation, properties, atmosphere, wind, solver):
    body = replace(properties, mass_kg=2.0, strength_pa=0.5e6)
    settings = replace(TRACKS, solver=solver)
    result = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(11), settings)
    reference = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(11),
                                 replace(TRACKS, solver="scipy"))  # fmt: skip
    for record, other in zip(result.records, reference.records, strict=True):
        assert np.isnan(record.luminous_end_time_s) == np.isnan(other.luminous_end_time_s)
        if record.luminous_end_state is not None:
            assert record.luminous_end_time_s == pytest.approx(other.luminous_end_time_s, abs=1e-6)
            assert np.linalg.norm(record.luminous_end_state[:3] - other.luminous_end_state[:3]) < 0.1
        assert (record.track is None) == (other.track is None)
        if record.track is not None:
            times = np.linspace(record.start_time_s, record.luminous_until_s, 7)
            assert np.allclose(record.track.states(times)[:3], other.track.states(times)[:3], atol=0.1)
            # the track ends at the recorded crossing (or the end) and starts at the start state
            assert record.track.states([record.start_time_s])[:, 0] == pytest.approx(record.start_state, rel=1e-12)
            if record.luminous_end_state is not None and record.luminous_end_time_s <= record.end_time_s:
                last = record.track.states([record.luminous_end_time_s])[:, 0]
                assert np.linalg.norm(last[3:6]) == pytest.approx(LUMINOUS_SPEED, abs=1e-3)


def reference_light_curve(result, dynamics, times, luminous_speed_m_s=LUMINOUS_SPEED):
    """Power radiated by the bodies, re-flying each record densely (the light curve before the tracks were kept)."""
    bodies = np.zeros_like(times)
    for record in result.records:
        if record.end_time_s <= record.start_time_s or np.linalg.norm(record.start_state[3:6]) <= luminous_speed_m_s:
            continue
        record_dynamics = dynamics.with_drag_factor(record.drag_factor)
        solution = solve_ivp(record_dynamics.rhs, (record.start_time_s, record.end_time_s), record.start_state,
                             method="RK45", rtol=1e-8, atol=1e-6, dense_output=True, events=_slowed)  # fmt: skip
        inside = (times >= record.start_time_s) & (times <= solution.t[-1])
        t = times[inside]
        states = solution.sol(t)
        rates = np.array([record_dynamics.rhs(tk, states[:, k]) for k, tk in enumerate(t)]).T
        speed = np.linalg.norm(states[3:6], axis=0)
        drag = np.array([record_dynamics.drag_acceleration(states[:, k]) for k in range(len(t))]).T  # issue #10
        energy_rate = 0.5 * speed**2 * rates[6] + states[6] * np.einsum("ij,ij->j", states[3:6], drag)
        tau = luminous_efficiency(speed, states[6])
        bodies[inside] += np.maximum(np.where(speed > luminous_speed_m_s, -tau * energy_rate, 0.0), 0.0)
    return bodies


def _novo_mesto_meteoroid():
    path = Path(__file__).resolve().parents[1] / "scripts" / "studies" / "novo_mesto_light_curve.py"
    spec = importlib.util.spec_from_file_location("novo_mesto_light_curve", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.metsim_meteoroid()


@pytest.mark.parametrize("fall", ["hamburg_2018", "novo_mesto_2020"])
def test_light_curve_from_tracks_matches_re_flying(fall):
    case = mf.load_case(fall)
    observation = case.observation
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    wind = case.winds("era5")[0]
    meteoroid = mf.hamburg_2018_calibrated() if fall == "hamburg_2018" else _novo_mesto_meteoroid()
    result = mf.simulate_fall(observation, meteoroid, atmosphere, wind, mf.NumpyRandomSource(1), TRACKS)
    dynamics = FragmentDynamics(meteoroid, atmosphere, wind, observation.ground_height_m, TRACKS)
    curve = model_light_curve(result, dynamics, atmosphere)
    reference = reference_light_curve(result, dynamics, curve.time_s)
    bright = reference > 1e-3 * reference.max()
    assert bright.sum() > 100
    magnitude_difference = 2.5 * np.log10(curve.bodies_w[bright] / reference[bright])
    assert np.max(np.abs(magnitude_difference)) < 0.01


def test_light_curve_needs_the_tracks(observation, atmosphere, wind):
    properties = mf.hamburg_2018_calibrated()
    result = mf.simulate_fall(observation, properties, atmosphere, wind, mf.NumpyRandomSource(4))
    dynamics = FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m)
    with pytest.raises(ValueError, match="record_tracks"):
        model_light_curve(result, dynamics, atmosphere)
