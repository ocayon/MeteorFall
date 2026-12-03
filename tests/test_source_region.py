"""Source-region labels: resonances, Tisserand parameter, NEO groups, belt zones."""

import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.source_region import (
    JUPITER_RESONANCES_AU,
    JUPITER_SEMI_MAJOR_AXIS_AU,
    SourceRegionSummary,
    tisserand_eccentricity,
)


@pytest.mark.parametrize("name, a_au", [("4:1", 2.065), ("3:1", 2.502), ("5:2", 2.825), ("7:3", 2.958), ("2:1", 3.278)])
def test_resonance_locations(name, a_au):
    assert JUPITER_RESONANCES_AU[name] == pytest.approx(a_au, abs=0.002)


def test_tisserand_of_jupiter_is_three():
    assert mf.tisserand_jupiter(JUPITER_SEMI_MAJOR_AXIS_AU, 0.0, 0.0) == pytest.approx(3.0)


def test_tisserand_of_hamburg_matches_brown_et_al():
    assert mf.tisserand_jupiter(2.73, 0.661, math.radians(0.604)) == pytest.approx(2.99, abs=0.005)


def test_tisserand_eccentricity_inverts_tisserand():
    a = np.array([2.0, 2.73, 4.0])
    e = tisserand_eccentricity(a, 3.0)
    assert mf.tisserand_jupiter(a, e, 0.0) == pytest.approx(3.0)


@pytest.mark.parametrize(
    "a_au, e, group",
    [(0.8, 0.1, "Atira"), (0.9, 0.2, "Aten"), (2.73, 0.661, "Apollo"), (2.0, 0.45, "Amor"), (2.5, 0.1, "not NEO")],
)
def test_neo_groups(a_au, e, group):
    assert mf.neo_group(a_au, e)[0] == group


@pytest.mark.parametrize("a_au, zone", [(1.9, "inside nu6"), (2.3, "inner"), (2.73, "middle"), (3.0, "outer"), (3.5, "beyond 2:1")])
def test_belt_zones(a_au, zone):
    assert mf.belt_zone(a_au)[0] == zone


def test_summary_fractions_add_up():
    rng = np.random.default_rng(0)
    a = rng.uniform(1.5, 3.5, 500)
    summary = SourceRegionSummary.from_elements(a, rng.uniform(0.3, 0.7, 500), np.zeros(500))
    assert sum(summary.group_fractions.values()) == pytest.approx(1.0)
    assert sum(summary.zone_fractions.values()) == pytest.approx(1.0)
    assert summary.n_orbits == 500
