"""The compiled integrator against the SciPy reference path (same RK45 algorithm)."""

from dataclasses import replace

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.dynamics import IntegrationSettings
from meteorfall.geodesy import geodetic_height, lla_to_ecef
from meteorfall.integrator import _geodetic_height

SCIPY = IntegrationSettings(solver="scipy")


@pytest.mark.parametrize("lat, lon, h", [(42.3, -83.6, 83e3), (-60.0, 10.0, 0.0), (89.9, 0.0, 5e3), (0.0, 179.0, -100.0)])
def test_compiled_geodetic_height_matches_reference(lat, lon, h):
    x, y, z = lla_to_ecef(lat, lon, h)
    assert _geodetic_height(x, y, z) == pytest.approx(geodetic_height(x, y, z), abs=1e-9)


def test_single_trajectory_matches_scipy(observation, properties, atmosphere, wind):
    unbroken = replace(properties, strength_pa=1e15)
    compiled = mf.simulate_fall(observation, unbroken, atmosphere, wind, mf.NumpyRandomSource(0)).records[0]
    reference = mf.simulate_fall(observation, unbroken, atmosphere, wind, mf.NumpyRandomSource(0), SCIPY).records[0]
    assert compiled.outcome is reference.outcome is mf.Outcome.GROUND
    assert np.linalg.norm(compiled.end_state[:3] - reference.end_state[:3]) < 0.05  # [m]
    assert compiled.end_time_s == pytest.approx(reference.end_time_s, abs=1e-4)
    assert compiled.end_state[6] == pytest.approx(reference.end_state[6], rel=1e-6)


def test_fragment_tree_matches_scipy(observation, properties, atmosphere, wind):
    body = replace(properties, mass_kg=2.0, strength_pa=0.5e6)
    compiled = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(11))
    reference = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(11), SCIPY)
    assert [r.fragment_id for r in compiled.records] == [r.fragment_id for r in reference.records]
    assert [r.outcome for r in compiled.records] == [r.outcome for r in reference.records]
    for a, b in zip(compiled.records, reference.records):
        assert np.linalg.norm(a.end_state[:3] - b.end_state[:3]) < 0.1  # [m]


def test_unknown_solver_is_rejected():
    with pytest.raises(ValueError, match="unknown solver"):
        IntegrationSettings(solver="euler")
