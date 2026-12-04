"""Fragmentation event: conservation laws, strength scaling, separation table and dispersion floor."""

from dataclasses import replace

import numpy as np
import pytest

from meteorfall.fragmentation import (
    BreakupConditions,
    Fragment,
    FragmentationEvent,
    apply_event,
    lateral_direction,
    separation_kick,
    split_in_two,
)
from meteorfall.randomness import NumpyRandomSource, SequenceRandomSource
from meteorfall.separation import (
    DISPERSION_CONSTANT_RANGE,
    dispersion_constant,
    normalised_separation_velocity,
    separation_velocity_with_floor,
)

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
    primary, secondary = split([0.6, 0.5, 0.3, 0.99])  # m1 = 0.8 m, m2 = 0.1 m; V_hat 0.87 above the floor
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


# Dispersion floor (issue #3) -------------------------------------------------

LOW_C, HIGH_C = DISPERSION_CONSTANT_RANGE


def test_dispersion_constant_spans_its_range():
    assert (LOW_C, HIGH_C) == (0.02, 0.1)
    assert dispersion_constant(0.0) == pytest.approx(LOW_C)
    assert dispersion_constant(0.5) == pytest.approx(0.5 * (LOW_C + HIGH_C))
    assert dispersion_constant(1.0) == pytest.approx(HIGH_C)


@pytest.mark.parametrize(
    "radius_ratio, mach, c, expected",
    [
        (0.1, 30.0, 0.04, 0.2),  # entrained in the two-sphere table: the floor sqrt(C)
        (0.0, 30.0, 0.02, np.sqrt(0.02)),  # vanishing fragment: still the floor
        (0.45, 30.0, 0.1, 1.06),  # surfing peak far above the floor
        (1.0, 50.0, 0.02, 0.2),  # identical spheres, floor below the table
        (1.0, 50.0, 0.1, np.sqrt(0.1)),  # identical spheres, floor above the table
    ],
)
def test_separation_velocity_is_the_larger_of_table_and_floor(radius_ratio, mach, c, expected):
    assert separation_velocity_with_floor(radius_ratio, mach, c) == pytest.approx(expected)
    assert separation_velocity_with_floor(radius_ratio, mach, c) >= normalised_separation_velocity(radius_ratio, mach)


@pytest.mark.parametrize("u, c", [(0.0, 0.02), (0.5, 0.06), (0.999, 0.02 + 0.999 * 0.08)])
def test_small_secondary_leaves_at_the_floor_speed(u, c):
    """m2/m1 = 1e-3 (radius ratio 0.1): zero in the two-sphere table, sqrt(C) with the floor."""
    primary, secondary = split([0.0, 0.001, 0.3, u])
    assert (secondary.state[6] / primary.state[6]) ** (1.0 / 3.0) == pytest.approx(0.1)
    assert normalised_separation_velocity(0.1, 50.0) == 0.0
    speed = np.linalg.norm(PARENT.state[3:6])
    kick = secondary.state[3:6] - PARENT.state[3:6]
    assert np.linalg.norm(kick) == pytest.approx(np.sqrt(c * CONDITIONS.air_density / 3400.0) * speed, rel=1e-12)
    assert kick @ PARENT.state[3:6] == pytest.approx(0.0, abs=1e-9 * speed * np.linalg.norm(kick))


def test_split_draws_four_numbers():
    random = SequenceRandomSource([0.4, 0.5, 0.3, 0.7, 0.123])
    split_in_two(PARENT, CONDITIONS, 3400.0, 0.25, random)
    assert random.n_drawn == 4


def test_floor_speed_is_spread_over_its_range():
    """Many tiny fragments: V_hat = sqrt(C) with C uniform in [0.02, 0.1]."""
    random = NumpyRandomSource(3)
    scale = np.sqrt(CONDITIONS.air_density / 3400.0) * np.linalg.norm(PARENT.state[3:6])
    v_hat = np.array([np.linalg.norm(separation_kick(PARENT.state[3:6], 0.05, CONDITIONS, 3400.0, random)) / scale
                      for _ in range(4000)])  # fmt: skip
    assert v_hat.min() >= np.sqrt(LOW_C) * (1 - 1e-12) and v_hat.max() <= np.sqrt(HIGH_C) * (1 + 1e-12)
    assert np.mean(v_hat**2) == pytest.approx(0.06, rel=0.02)  # mean C


def test_every_shed_fragment_of_a_power_law_event_moves_sideways():
    """30 power-law fragments shed from a main body: before issue #3 most had no lateral speed."""
    parent = Fragment("1", 3.0, np.array([6.4e6, 0.0, 0.0, -9e3, 3e3, 1e3, 100.0]), 5e6)
    conditions = BreakupConditions(air_density=0.04, air_temperature=220.0)
    event = FragmentationEvent(5e6, dust_fraction=(0.5, 0.5), fragment_fraction=(0.1, 0.1), n_fragments=30)
    main, shed = apply_event(parent, event, 7e6, conditions, 3400.0, 0.25, NumpyRandomSource(8))
    velocity = parent.state[3:6]
    floor = np.sqrt(LOW_C * conditions.air_density / 3400.0) * np.linalg.norm(velocity)
    kicks = np.array([f.state[3:6] - velocity for f in shed])
    assert np.all(np.linalg.norm(kicks, axis=1) >= floor * (1 - 1e-12))
    np.testing.assert_allclose(kicks @ velocity, 0.0, atol=1e-9 * np.linalg.norm(velocity) * floor)
    mach = np.linalg.norm(velocity) / np.sqrt(1.4 * 287.05 * conditions.air_temperature)
    table = [normalised_separation_velocity((f.state[6] / main.state[6]) ** (1.0 / 3.0), mach) for f in shed]
    assert np.mean(np.array(table) == 0.0) > 0.5  # most had no lateral speed in the two-sphere table


# Air-relative separation (issue #3) ------------------------------------------

SLOW_PARENT = Fragment("1", 2.0, np.array([5.3e5, -4.73e6, 4.31e6, -900.0, 1500.0, -2100.0, 120.0]), 0.3e6)
WIND = np.array([30.0, -45.0, 12.0])


@pytest.mark.parametrize("draws", [[0.0, 0.9, 0.3, 0.7], [0.2, 0.004, 0.6, 0.1], [0.0, 0.0915, 0.8, 0.5]])
def test_split_separates_relative_to_the_air(draws):
    """A parent at v in a wind w splits like a parent at v - w in calm air, shifted by w.

    At ~2.8 km/s (Mach 8-9) the table depends on the Mach number, so the ground speed would give another kick.
    """
    windy = BreakupConditions(1.0e-3, 240.0, tuple(WIND))
    calm = BreakupConditions(1.0e-3, 240.0)
    in_wind = split_in_two(SLOW_PARENT, windy, 3400.0, 0.25, SequenceRandomSource(draws))
    air_parent = replace(SLOW_PARENT, state=SLOW_PARENT.state - np.r_[0, 0, 0, WIND, 0])
    in_calm = split_in_two(air_parent, calm, 3400.0, 0.25, SequenceRandomSource(draws))
    for a, b in zip(in_wind, in_calm):
        np.testing.assert_allclose(a.state[3:6] - WIND, b.state[3:6], rtol=0, atol=1e-9)
        assert a.state[6] == b.state[6]
    kick = in_wind[1].state[3:6] - SLOW_PARENT.state[3:6]
    assert kick @ (SLOW_PARENT.state[3:6] - WIND) == pytest.approx(0.0, abs=1e-6)


def test_ground_speed_would_give_a_different_kick():
    """Guard for the test above: the wind changes the kick when only the ground velocity is used."""
    draws = [0.0, 0.0915, 0.8, 0.5]  # radius ratio ~0.45, on the Mach-dependent rise of the table
    windy = BreakupConditions(1.0e-3, 240.0, tuple(WIND))
    calm = BreakupConditions(1.0e-3, 240.0)
    _, with_wind = split_in_two(SLOW_PARENT, windy, 3400.0, 0.25, SequenceRandomSource(draws))
    _, without = split_in_two(SLOW_PARENT, calm, 3400.0, 0.25, SequenceRandomSource(draws))
    kick_with = np.linalg.norm(with_wind.state[3:6] - SLOW_PARENT.state[3:6])
    kick_without = np.linalg.norm(without.state[3:6] - SLOW_PARENT.state[3:6])
    assert abs(kick_with / kick_without - 1.0) > 1e-3


def test_event_separates_relative_to_the_air():
    event = FragmentationEvent(5e6, dust_fraction=(0.4, 0.6), fragment_fraction=(0.05, 0.1), n_fragments=8)
    windy = BreakupConditions(0.04, 220.0, tuple(WIND))
    calm = BreakupConditions(0.04, 220.0)
    main_w, shed_w = apply_event(SLOW_PARENT, event, 7e6, windy, 3400.0, 0.25, NumpyRandomSource(4))
    air_parent = replace(SLOW_PARENT, state=SLOW_PARENT.state - np.r_[0, 0, 0, WIND, 0])
    main_c, shed_c = apply_event(air_parent, event, 7e6, calm, 3400.0, 0.25, NumpyRandomSource(4))
    for a, b in zip([main_w, *shed_w], [main_c, *shed_c]):
        np.testing.assert_allclose(a.state[3:6] - WIND, b.state[3:6], rtol=0, atol=1e-9)
