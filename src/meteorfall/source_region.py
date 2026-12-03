"""Where an orbit sits among the near-Earth objects and the main-belt escape routes.

Definitions used to read an orbit (or a Monte Carlo set of orbits):

* NEO groups after CNEOS: Atira (a < 1 AU, Q < 0.983 AU), Aten (a < 1 AU,
  Q > 0.983 AU), Apollo (a > 1 AU, q < 1.017 AU), Amor (a > 1 AU,
  1.017 < q < 1.3 AU).
* Tisserand parameter with respect to Jupiter, T_J. Asteroidal orbits have
  T_J > 3; Jupiter-family comets have 2 < T_J < 3.
* Jupiter mean-motion resonances at a = a_J (q/p)^(2/3), and the belt zones
  they bound: inner (nu6 to 3:1), middle (3:1 to 5:2), outer (5:2 to 2:1).

These are geometric labels, not source probabilities. Close encounters with
the terrestrial planets change a after a body leaves the belt, so the zone of
the present a is a hint, not an origin. Escape-route probabilities need a
NEO population model (Granvik et al. 2018); see ``docs/source_region.md``.
"""

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

JUPITER_SEMI_MAJOR_AXIS_AU = 5.2029
"""Mean semi-major axis of Jupiter, J2000 (Standish & Williams) [AU]."""

EARTH_PERIHELION_AU = 0.983
EARTH_APHELION_AU = 1.017
AMOR_PERIHELION_LIMIT_AU = 1.3

NU6_LOW_INCLINATION_AU = 2.1
"""Approximate inner edge of the main belt set by the nu6 secular resonance at low inclination [AU]."""


def resonance_semi_major_axis(asteroid_orbits: int, jupiter_orbits: int) -> float:
    """Semi-major axis of a Jupiter mean-motion resonance [AU].

    Args:
        asteroid_orbits (int): p of the p:q resonance: orbits of the asteroid
            in the time Jupiter makes q.
        jupiter_orbits (int): q of the p:q resonance.

    Returns:
        float: a = a_J (q / p)^(2/3) [AU].
    """
    return JUPITER_SEMI_MAJOR_AXIS_AU * (jupiter_orbits / asteroid_orbits) ** (2.0 / 3.0)


JUPITER_RESONANCES_AU: Mapping[str, float] = {
    name: resonance_semi_major_axis(*map(int, name.split(":"))) for name in ("4:1", "3:1", "5:2", "7:3", "2:1")
}
"""Main-belt Jupiter mean-motion resonances [AU], by name."""

BELT_ZONES_AU: Mapping[str, tuple[float, float]] = {
    "inner": (NU6_LOW_INCLINATION_AU, JUPITER_RESONANCES_AU["3:1"]),
    "middle": (JUPITER_RESONANCES_AU["3:1"], JUPITER_RESONANCES_AU["5:2"]),
    "outer": (JUPITER_RESONANCES_AU["5:2"], JUPITER_RESONANCES_AU["2:1"]),
}
"""Main-belt zones bounded by nu6 and the 3:1, 5:2 and 2:1 resonances [AU]."""


def tisserand_jupiter(a_au, eccentricity, inclination_rad):
    """Tisserand parameter with respect to Jupiter.

    T_J = a_J / a + 2 cos(i) sqrt(a / a_J (1 - e^2)), with i in the ecliptic
    (Jupiter's 1.3 deg inclination is neglected).

    Args:
        a_au (float | np.ndarray): Semi-major axis [AU].
        eccentricity (float | np.ndarray): Eccentricity.
        inclination_rad (float | np.ndarray): Inclination [rad].

    Returns:
        float | np.ndarray: T_J.
    """
    a_au = np.asarray(a_au, dtype=float)
    ratio = a_au / JUPITER_SEMI_MAJOR_AXIS_AU
    value = 1.0 / ratio + 2.0 * np.cos(inclination_rad) * np.sqrt(ratio * (1.0 - np.asarray(eccentricity) ** 2))
    return value if value.ndim else float(value)


def tisserand_eccentricity(a_au, tisserand: float = 3.0):
    """Eccentricity at which T_J equals ``tisserand`` for i = 0 (NaN where there is none).

    Args:
        a_au (float | np.ndarray): Semi-major axis [AU].
        tisserand (float): Value of T_J.

    Returns:
        np.ndarray: Eccentricity.
    """
    a_au = np.asarray(a_au, dtype=float)
    root = (tisserand - JUPITER_SEMI_MAJOR_AXIS_AU / a_au) / 2.0
    one_minus_e2 = root**2 * JUPITER_SEMI_MAJOR_AXIS_AU / a_au
    valid = (root >= 0.0) & (one_minus_e2 <= 1.0)
    return np.where(valid, np.sqrt(np.clip(1.0 - one_minus_e2, 0.0, 1.0)), np.nan)


def neo_group(a_au, eccentricity) -> np.ndarray:
    """NEO group (CNEOS definitions) of one or more orbits.

    Args:
        a_au (float | np.ndarray): Semi-major axis [AU].
        eccentricity (float | np.ndarray): Eccentricity.

    Returns:
        np.ndarray: "Atira", "Aten", "Apollo", "Amor" or "not NEO" per orbit.
    """
    a_au = np.atleast_1d(np.asarray(a_au, dtype=float))
    eccentricity = np.atleast_1d(np.asarray(eccentricity, dtype=float))
    perihelion = a_au * (1.0 - eccentricity)
    aphelion = a_au * (1.0 + eccentricity)
    return np.select(
        [
            (a_au < 1.0) & (aphelion < EARTH_PERIHELION_AU),
            a_au < 1.0,
            perihelion < EARTH_APHELION_AU,
            perihelion < AMOR_PERIHELION_LIMIT_AU,
        ],
        ["Atira", "Aten", "Apollo", "Amor"],
        default="not NEO",
    )


def belt_zone(a_au) -> np.ndarray:
    """Main-belt zone of the present semi-major axis (see :data:`BELT_ZONES_AU`).

    Args:
        a_au (float | np.ndarray): Semi-major axis [AU].

    Returns:
        np.ndarray: "inner", "middle", "outer", "inside nu6" or "beyond 2:1" per orbit.
    """
    a_au = np.atleast_1d(np.asarray(a_au, dtype=float))
    conditions = [(a_au >= low) & (a_au < high) for low, high in BELT_ZONES_AU.values()]
    conditions.append(a_au < NU6_LOW_INCLINATION_AU)
    return np.select(conditions, [*BELT_ZONES_AU, "inside nu6"], default="beyond 2:1")


@dataclass(frozen=True)
class SourceRegionSummary:
    """Fractions of a set of orbits in each NEO group and belt zone, and T_J.

    Attributes:
        n_orbits (int): Number of orbits.
        group_fractions (dict[str, float]): Fraction in each NEO group.
        zone_fractions (dict[str, float]): Fraction in each belt zone of the present a.
        tisserand_median (float): Median T_J.
        tisserand_std (float): Standard deviation of T_J.
        fraction_comet_like (float): Fraction with T_J < 3.
        resonance_distance_au (dict[str, float]): Median a minus each resonance [AU].
    """

    n_orbits: int
    group_fractions: dict[str, float]
    zone_fractions: dict[str, float]
    tisserand_median: float
    tisserand_std: float
    fraction_comet_like: float
    resonance_distance_au: dict[str, float]

    @classmethod
    def from_elements(cls, a_au, eccentricity, inclination_rad) -> "SourceRegionSummary":
        """Summarise a set of orbits.

        Args:
            a_au (np.ndarray): Semi-major axes [AU].
            eccentricity (np.ndarray): Eccentricities.
            inclination_rad (np.ndarray): Inclinations [rad].

        Returns:
            SourceRegionSummary: The summary.
        """
        a_au = np.atleast_1d(np.asarray(a_au, dtype=float))
        tisserand = np.atleast_1d(tisserand_jupiter(a_au, eccentricity, inclination_rad))
        median_a = float(np.median(a_au))
        return cls(
            n_orbits=a_au.size,
            group_fractions=_fractions(neo_group(a_au, eccentricity)),
            zone_fractions=_fractions(belt_zone(a_au)),
            tisserand_median=float(np.median(tisserand)),
            tisserand_std=float(np.std(tisserand)),
            fraction_comet_like=float(np.mean(tisserand < 3.0)),
            resonance_distance_au={name: median_a - a for name, a in JUPITER_RESONANCES_AU.items()},
        )


def _fractions(labels: np.ndarray) -> dict[str, float]:
    names, counts = np.unique(labels, return_counts=True)
    return {str(name): float(count) / labels.size for name, count in zip(names, counts)}
