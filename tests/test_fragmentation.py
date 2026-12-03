"""Fragmentation event: conservation laws, strength scaling and separation table."""

import numpy as np
import pytest

from meteorfall.fragmentation import BreakupConditions, Fragment, lateral_direction, split_in_two
from meteorfall.randomness import NumpyRandomSource, SequenceRandomSource
from meteorfall.separation import normalised_separation_velocity

PARENT = Fragment(
    fragment_id="1",
    time_s=2.0,
    state=np.array([5.3e5, -4.73e6, 4.31e6, -1.9e3, 8.4e3, -1.3e4, 120.0]),
    strength_pa=0.3e6,
)
CONDITIONS = BreakupConditions(air_density=1.0e-3, air_temperature=240.0)


def split(draws):
    return split_in_two(PARENT, CONDITIONS, 3400.0, 0.25, SequenceRandomSource(draws))


def test_masses_follow_thesis_rule():
    primary, secondary = split([0.4, 0.5, 0.3, 0.7])
    assert primary.state[6] == pytest.approx(0.7 * 120.0)
    assert secondary.state[6] == pytest.approx(0.5 * 0.3 * 120.0)


def test_momentum_is_conserved_with_dust_at_parent_velocity():
    primary, secondary = split([0.9, 0.95, 0.2, 0.6])
    m_dust = PARENT.state[6] - primary.state[6] - secondary.state[6]
    momentum = primary.state[6] * primary.state[3:6] + secondary.state[6] * secondary.state[3:6]
    momentum += m_dust * PARENT.state[3:6]
    np.testing.assert_allclose(momentum, PARENT.state[6] * PARENT.state[3:6], rtol=1e-12)


def test_children_start_at_parent_position_and_time():
    for child in split([0.1, 0.2, 0.3, 0.4]):
        np.testing.assert_array_equal(child.state[:3], PARENT.state[:3])
        assert child.time_s == PARENT.time_s


def test_strength_scaling():
    primary, secondary = split([0.4, 0.5, 0.3, 0.7])
    assert primary.strength_pa == pytest.approx(0.3e6 * (120.0 / primary.state[6]) ** 0.25)
    assert secondary.strength_pa == pytest.approx(0.3e6 * (120.0 / secondary.state[6]) ** 0.25)
    assert [c.fragment_id for c in (primary, secondary)] == ["11", "12"]


def test_lateral_velocity_is_perpendicular():
    # primary 0.5, secondary 0.45 of the parent: mass ratio 0.9, inside the table
    _, secondary = split([0.0, 0.9, 0.3, 0.7])
    kick = secondary.state[3:6] - PARENT.state[3:6]
    parent_velocity = PARENT.state[3:6]
    assert np.linalg.norm(kick) > 1.0
    cosine = kick @ parent_velocity / (np.linalg.norm(kick) * np.linalg.norm(parent_velocity))
    assert abs(cosine) < 1e-12


@pytest.mark.parametrize("velocity", [PARENT.state[3:6], np.array([0.0, 0.0, -1.0]), np.array([1.0, 0.0, 0.0])])
def test_lateral_direction_is_isotropic(velocity):
    random = NumpyRandomSource(7)
    directions = np.array([lateral_direction(velocity, random) for _ in range(20000)])
    np.testing.assert_allclose(np.linalg.norm(directions, axis=1), 1.0)
    np.testing.assert_allclose(directions @ velocity, 0.0, atol=1e-9 * np.linalg.norm(velocity))
    assert np.linalg.norm(directions.mean(axis=0)) < 0.02  # no preferred side
    unit = velocity / np.linalg.norm(velocity)
    np.testing.assert_allclose(np.cov(directions.T) + np.outer(unit, unit) / 2.0, np.eye(3) / 2.0, atol=0.01)


def test_lateral_direction_uses_one_draw():
    random = SequenceRandomSource([0.25])
    direction = lateral_direction(np.array([0.0, 0.0, -1.0]), random)
    assert random.n_drawn == 1
    assert direction @ direction == pytest.approx(1.0)


def test_lateral_speed_follows_passey_melosh_with_radius_ratio():
    """m2/m1 = 1/8 is a radius ratio of 0.5: V_T = V_hat(0.5, Ma 25) sqrt(rho_a/rho_m) V."""
    primary, secondary = split([0.6, 0.5, 0.3])  # m1 = 0.8 m, m2 = 0.1 m
    assert secondary.state[6] / primary.state[6] == pytest.approx(0.125)
    speed = np.linalg.norm(PARENT.state[3:6])
    expected = 0.87 * np.sqrt(CONDITIONS.air_density / 3400.0) * speed
    assert np.linalg.norm(secondary.state[3:6] - PARENT.state[3:6]) == pytest.approx(expected, rel=1e-12)


def test_identical_spheres_give_passey_melosh_c_of_0_04():
    """Laurence & Deiterding (2011): C = 0.04 for r2/r1 = 1, i.e. V_hat = sqrt(C) = 0.2."""
    assert normalised_separation_velocity(1.0, 17.5) ** 2 == pytest.approx(0.04)


@pytest.mark.parametrize(
    "radius_ratio, mach, expected",
    [
        (0.45, 30.0, 1.06),  # Mach 25 table, shock-wave surfing peak
        (0.45, 17.5, 0.5 * (0.98 + 1.06)),  # halfway between Mach 10 and 25
        (0.1, 30.0, 0.0),  # below the tabulated ratio: entrained
        (0.5, 3.0, 0.5),  # below Mach 4: Mach 4 table (thesis code: undefined)
        (0.5, 10.0, 0.9),  # exactly on a node (thesis code: undefined)
        (0.3, 8.0, 0.5 * 0.265),  # Mach 6 entrained (0), Mach 10 interpolated (0.265)
        (1.0, 50.0, 0.2),  # identical spheres
    ],
)
def test_normalised_separation_velocity(radius_ratio, mach, expected):
    assert normalised_separation_velocity(radius_ratio, mach) == pytest.approx(expected)
