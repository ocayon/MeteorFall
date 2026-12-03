"""Comparison of the model with each recovered meteorite at the place of the find."""

from dataclasses import dataclass
import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.strewn_field import FindScore, compare_finds


@dataclass
class FakeResult:
    """Only what compare_finds reads from a FallResult."""

    impact_points: np.ndarray
    impact_masses: np.ndarray


@pytest.fixture
def frame(observation):
    return mf.TrackFrame.from_observation(observation)


@pytest.fixture
def finds():
    return [f for f in mf.hamburg_2018_recoveries() if f.mass_kg >= 1e-3][:5]


def test_fragments_on_the_finds_give_their_mass_ratio(frame, finds):
    points = np.array([[f.lat_deg, f.lon_deg] for f in finds])
    masses = np.array([2.0 * f.mass_kg for f in finds])
    comparisons = compare_finds([FakeResult(points, masses)] * 3, finds, frame, radius_km=0.005)
    assert len(comparisons) == len(finds)
    for comparison in comparisons:
        assert comparison.hit_fraction == 1.0
        assert comparison.log_mass_ratio == pytest.approx(-math.log10(2.0))
    score = FindScore.from_comparisons(comparisons)
    assert score.covered_fraction == 1.0
    assert score.median_log_mass_ratio == pytest.approx(-math.log10(2.0))


def test_finds_far_from_the_model_are_not_covered(frame, finds):
    far = np.array([[finds[0].lat_deg + 0.1, finds[0].lon_deg]])  # 11 km north
    comparisons = compare_finds([FakeResult(far, np.array([0.05]))], finds, frame)
    assert all(c.hit_fraction == 0.0 and math.isnan(c.log_mass_ratio) for c in comparisons)
    assert FindScore.from_comparisons(comparisons).covered_fraction == 0.0


def test_finds_below_the_model_minimum_mass_are_skipped(frame):
    all_finds = mf.hamburg_2018_recoveries()
    comparisons = compare_finds([FakeResult(np.empty((0, 2)), np.empty(0))], all_finds, frame)
    assert len(comparisons) == sum(f.mass_kg >= 1e-3 for f in all_finds)
