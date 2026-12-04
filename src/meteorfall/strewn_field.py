"""Strewn-field coordinates and statistics, for comparison with recovered meteorites.

Impact points are expressed in a local track frame on the ground: the
origin is the ground point below the last observed trajectory point, the
along-track axis points in the direction of flight (horizontal projection
of the observed chord) and the cross-track axis points to the left of it.
"""

from dataclasses import dataclass
import math

import numpy as np

from .cases import FallObservation, RecoveredMeteorite
from .constants import WGS84_A, WGS84_F
from .geodesy import ecef_to_enu_vector, lla_to_ecef
from .simulation import FallResult


@dataclass(frozen=True)
class TrackFrame:
    """Local ground frame aligned with the fireball track.

    Attributes:
        origin_lat_deg (float): Latitude of the origin [deg].
        origin_lon_deg (float): Longitude of the origin [deg].
        origin_height_m (float): Ellipsoidal height of the origin [m].
        azimuth_deg (float): Azimuth of the direction of flight, clockwise from north [deg].
    """

    origin_lat_deg: float
    origin_lon_deg: float
    origin_height_m: float
    azimuth_deg: float

    @classmethod
    def from_observation(cls, observation: FallObservation) -> "TrackFrame":
        """Frame below the last observed point, along the observed chord."""
        east, north, _ = ecef_to_enu_vector(
            observation.end_ecef - observation.start_ecef, observation.end_lat_deg, observation.end_lon_deg
        )
        azimuth = math.degrees(math.atan2(east, north)) % 360.0
        return cls(observation.end_lat_deg, observation.end_lon_deg, observation.ground_height_m, azimuth)

    def to_track(self, lat_deg: np.ndarray, lon_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Along- and cross-track coordinates of ground points.

        Args:
            lat_deg (np.ndarray): Latitudes [deg].
            lon_deg (np.ndarray): Longitudes [deg].

        Returns:
            tuple[np.ndarray, np.ndarray]: Along-track (downrange positive) and
            cross-track (left of the direction of flight positive) distances [km].
        """
        origin = lla_to_ecef(self.origin_lat_deg, self.origin_lon_deg, self.origin_height_m)
        sin_az, cos_az = math.sin(math.radians(self.azimuth_deg)), math.cos(math.radians(self.azimuth_deg))
        along, cross = [], []
        for lat, lon in zip(np.atleast_1d(lat_deg), np.atleast_1d(lon_deg)):
            point = lla_to_ecef(float(lat), float(lon), self.origin_height_m)
            east, north, _ = ecef_to_enu_vector(point - origin, self.origin_lat_deg, self.origin_lon_deg)
            along.append((east * sin_az + north * cos_az) / 1000.0)
            cross.append((-east * cos_az + north * sin_az) / 1000.0)
        return np.array(along), np.array(cross)

    def to_lat_lon(self, along_km: np.ndarray, cross_km: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Latitude and longitude of track coordinates (inverse of :meth:`to_track`).

        Uses the local tangent plane with the ellipsoid's radii of curvature at
        the origin: within a few metres over a strewn field (tens of km).

        Args:
            along_km (np.ndarray): Along-track distances [km].
            cross_km (np.ndarray): Cross-track distances [km].

        Returns:
            tuple[np.ndarray, np.ndarray]: Latitudes and longitudes [deg].
        """
        sin_az, cos_az = math.sin(math.radians(self.azimuth_deg)), math.cos(math.radians(self.azimuth_deg))
        along = np.asarray(along_km, dtype=float) * 1000.0
        cross = np.asarray(cross_km, dtype=float) * 1000.0
        east = along * sin_az - cross * cos_az
        north = along * cos_az + cross * sin_az
        lat0 = math.radians(self.origin_lat_deg)
        e2 = WGS84_F * (2.0 - WGS84_F)
        w = math.sqrt(1.0 - e2 * math.sin(lat0) ** 2)
        meridian = WGS84_A * (1.0 - e2) / w**3 + self.origin_height_m
        prime_vertical = WGS84_A / w + self.origin_height_m
        lat = self.origin_lat_deg + np.degrees(north / meridian)
        lon = self.origin_lon_deg + np.degrees(east / (prime_vertical * math.cos(lat0)))
        return lat, lon


@dataclass(frozen=True)
class MassRange:
    """Mass interval used to compare model fragments with recoveries [kg]."""

    low_kg: float = 1e-3
    high_kg: float = 0.11

    def contains(self, mass_kg: np.ndarray) -> np.ndarray:
        """Boolean mask of masses inside the interval."""
        mass_kg = np.asarray(mass_kg)
        return (mass_kg >= self.low_kg) & (mass_kg <= self.high_kg)


@dataclass(frozen=True)
class FieldStatistics:
    """Location statistics of fragments within a mass range.

    Attributes:
        n_fragments (int): Number of fragments.
        median_along_km (float): Median along-track position [km].
        mean_cross_km (float): Mean cross-track position [km].
        along_km_per_decade (float): Least-squares slope of along-track
            position against log10(mass) [km per decade of mass].
        spread_cross_km (float): Standard deviation of the cross-track position [km].
    """

    n_fragments: int
    median_along_km: float
    mean_cross_km: float
    along_km_per_decade: float
    spread_cross_km: float

    @classmethod
    def from_points(cls, along_km: np.ndarray, cross_km: np.ndarray, mass_kg: np.ndarray) -> "FieldStatistics":
        """Statistics of the given points (already filtered by mass)."""
        slope = float(np.polyfit(np.log10(mass_kg), along_km, 1)[0]) if len(mass_kg) > 2 else math.nan
        return cls(
            n_fragments=len(mass_kg),
            median_along_km=float(np.median(along_km)),
            mean_cross_km=float(np.mean(cross_km)),
            along_km_per_decade=slope,
            spread_cross_km=float(np.std(cross_km)),
        )


def recovered_statistics(
    recoveries: list[RecoveredMeteorite], frame: TrackFrame, mass_range: MassRange = MassRange()
) -> FieldStatistics:
    """Field statistics of recovered meteorites within ``mass_range``."""
    mass = np.array([m.mass_kg for m in recoveries])
    keep = mass_range.contains(mass)
    along, cross = frame.to_track(
        np.array([m.lat_deg for m in recoveries])[keep], np.array([m.lon_deg for m in recoveries])[keep]
    )
    return FieldStatistics.from_points(along, cross, mass[keep])


@dataclass(frozen=True)
class MonteCarloSummary:
    """Fragment counts per run and pooled field statistics of a Monte Carlo set.

    Attributes:
        n_runs (int): Number of simulated falls.
        ground_fragments_per_run (float): Mean number of fragments on the ground.
        breakups_per_run (float): Mean number of breakups.
        ground_mass_per_run_kg (float): Mean total mass on the ground [kg].
        largest_fragment_kg (float): Median over runs of the largest ground fragment [kg].
        field (FieldStatistics): Pooled statistics of fragments in the mass range.
    """

    n_runs: int
    ground_fragments_per_run: float
    breakups_per_run: float
    ground_mass_per_run_kg: float
    largest_fragment_kg: float
    field: FieldStatistics

    @classmethod
    def from_results(
        cls, results: list[FallResult], frame: TrackFrame, mass_range: MassRange = MassRange()
    ) -> "MonteCarloSummary":
        """Summarise a list of simulated falls."""
        points = np.concatenate([r.impact_points for r in results])
        mass = np.concatenate([r.impact_masses for r in results])
        keep = mass_range.contains(mass)
        along, cross = frame.to_track(points[keep, 0], points[keep, 1])
        return cls(
            n_runs=len(results),
            ground_fragments_per_run=float(np.mean([len(r.ground_records) for r in results])),
            breakups_per_run=float(np.mean([r.n_breakups for r in results])),
            ground_mass_per_run_kg=float(np.mean([r.impact_masses.sum() for r in results])),
            largest_fragment_kg=float(np.median([r.impact_masses.max(initial=0.0) for r in results])),
            field=FieldStatistics.from_points(along, cross, mass[keep]),
        )


def representative_run(results: list[FallResult], frame: TrackFrame, mass_range: MassRange = MassRange()) -> int:
    """Index of the run closest to the typical outcome, for drawing one fall.

    The run whose median along-track position of fragments in the mass range
    is closest to the median of that value over all runs.

    Args:
        results (list[FallResult]): Monte Carlo falls.
        frame (TrackFrame): Track frame of the fall.
        mass_range (MassRange): Fragments considered.

    Returns:
        int: Index into ``results``.
    """
    medians = np.full(len(results), np.nan)
    for i, result in enumerate(results):
        keep = mass_range.contains(result.impact_masses)
        if keep.any():
            along, _ = frame.to_track(result.impact_points[keep, 0], result.impact_points[keep, 1])
            medians[i] = np.median(along)
    if not np.isfinite(medians).any():
        return 0
    return int(np.nanargmin(np.abs(medians - np.nanmedian(medians))))


# Comparison at the finds ------------------------------------------------------
#
# The recovered meteorites are not a complete sample: searches covered some
# places (frozen lakes, roads, fields) and not others, and small stones are
# rarely found. A model fragment where nothing was found is therefore no
# evidence against the model. A find is: the model should put fragments at
# the place of each find, and of a similar mass.


@dataclass(frozen=True)
class FindComparison:
    """The model at the place of one recovered meteorite.

    Attributes:
        meteorite (RecoveredMeteorite): The find.
        along_km (float): Along-track position of the find [km].
        cross_km (float): Cross-track position of the find [km].
        hit_fraction (float): Fraction of runs with at least one model fragment
            within the radius.
        model_mass_kg (float): Median mass of the model fragments within the
            radius, all runs pooled [kg] (NaN if there are none).
        model_mass_range_kg (tuple[float, float]): 16th and 84th percentiles [kg].
        log_mass_ratio (float): log10(find mass / model median mass); positive
            when the find is heavier than the model predicts there (NaN if no
            fragment is within the radius).
    """

    meteorite: RecoveredMeteorite
    along_km: float
    cross_km: float
    hit_fraction: float
    model_mass_kg: float
    model_mass_range_kg: tuple[float, float]
    log_mass_ratio: float


def compare_finds(
    results: list[FallResult],
    recoveries: list[RecoveredMeteorite],
    frame: TrackFrame,
    radius_km: float = 0.25,
    min_mass_kg: float = 1e-3,
) -> list[FindComparison]:
    """Compare the model with each find at the place of the find.

    Args:
        results (list[FallResult]): Monte Carlo falls.
        recoveries (list[RecoveredMeteorite]): Recovered meteorites.
        frame (TrackFrame): Track frame of the fall.
        radius_km (float): Radius around each find within which model
            fragments count [km].
        min_mass_kg (float): Finds lighter than this are skipped; the model
            stops following fragments below its minimum mass (1 g by default).

    Returns:
        list[FindComparison]: One entry per find heavier than ``min_mass_kg``.
    """
    runs = []
    for result in results:
        points = result.impact_points
        along, cross = frame.to_track(points[:, 0], points[:, 1]) if len(points) else (np.empty(0), np.empty(0))
        runs.append((np.asarray(along), np.asarray(cross), result.impact_masses))

    comparisons = []
    for meteorite in recoveries:
        if meteorite.mass_kg < min_mass_kg:
            continue
        along_find, cross_find = frame.to_track(np.array([meteorite.lat_deg]), np.array([meteorite.lon_deg]))
        find_along, find_cross = float(np.ravel(along_find)[0]), float(np.ravel(cross_find)[0])
        hits = 0
        nearby = []
        for along, cross, mass in runs:
            inside = np.hypot(along - find_along, cross - find_cross) <= radius_km
            hits += bool(inside.any())
            nearby.append(mass[inside])
        masses = np.concatenate(nearby)
        if masses.size:
            median = float(np.median(masses))
            low, high = (float(q) for q in np.percentile(masses, [16.0, 84.0]))
            ratio = math.log10(meteorite.mass_kg / median)
        else:
            median, low, high, ratio = math.nan, math.nan, math.nan, math.nan
        comparisons.append(
            FindComparison(meteorite, find_along, find_cross, hits / max(len(results), 1), median, (low, high), ratio)
        )
    return comparisons


@dataclass(frozen=True)
class FindScore:
    """Summary of :func:`compare_finds`.

    Attributes:
        n_finds (int): Finds compared.
        covered_fraction (float): Fraction of finds with model fragments within
            the radius in at least one run.
        mean_hit_fraction (float): Mean over finds of the fraction of runs that
            put a fragment within the radius.
        median_log_mass_ratio (float): Median over covered finds of
            log10(find mass / model mass); 0 when the model predicts the right
            mass where stones were found, positive when it predicts too little.
        median_abs_log_mass_ratio (float): Median of its absolute value [decades].
    """

    n_finds: int
    covered_fraction: float
    mean_hit_fraction: float
    median_log_mass_ratio: float
    median_abs_log_mass_ratio: float

    @classmethod
    def from_comparisons(cls, comparisons: list[FindComparison]) -> "FindScore":
        """Summarise per-find comparisons."""
        ratios = np.array([c.log_mass_ratio for c in comparisons])
        covered = np.isfinite(ratios)
        return cls(
            n_finds=len(comparisons),
            covered_fraction=float(np.mean(covered)) if comparisons else math.nan,
            mean_hit_fraction=float(np.mean([c.hit_fraction for c in comparisons])) if comparisons else math.nan,
            median_log_mass_ratio=float(np.median(ratios[covered])) if covered.any() else math.nan,
            median_abs_log_mass_ratio=float(np.median(np.abs(ratios[covered]))) if covered.any() else math.nan,
        )


@dataclass(frozen=True)
class MassAndPosition:
    """Stone masses and positions of the model against the finds, separated.

    The model mass at a find mixes the two: the field is sorted by mass, so a field that is shifted puts heavier
    or lighter stones where the finds are. This separates them.

    Attributes:
        n_finds (int): Finds compared (1 g or more).
        found_median_mass_kg (float): Median mass of the finds [kg].
        model_median_mass_kg (float): Median mass of the model stones of 1 g or more, all runs [kg].
        along_offset_km (float): Where the model puts stones of each found mass, minus where it was found,
            along the track (median over the finds) [km].
        cross_offset_km (float): The same across the track [km].
    """

    n_finds: int
    found_median_mass_kg: float
    model_median_mass_kg: float
    along_offset_km: float
    cross_offset_km: float


def mass_and_position(
    results: list[FallResult],
    recoveries: list[RecoveredMeteorite],
    frame: TrackFrame,
    min_mass_kg: float = 1e-3,
    mass_window_dex: float = 0.1,
) -> MassAndPosition | None:
    """Compare the masses of model stones and finds, and where the model puts stones of each found mass.

    Args:
        results (list[FallResult]): Monte Carlo runs.
        recoveries (list[RecoveredMeteorite]): Finds.
        frame (TrackFrame): Track frame.
        min_mass_kg (float): Stones and finds below this are left out [kg].
        mass_window_dex (float): Model stones within this many decades of a find's mass count as its mass.

    Returns:
        MassAndPosition | None: None if there are no finds or no model stones of 1 g or more.
    """
    finds = [f for f in recoveries if f.mass_kg >= min_mass_kg]
    if not finds or not results:
        return None
    points = np.concatenate([r.impact_points for r in results])
    masses = np.concatenate([r.impact_masses for r in results])
    keep = masses >= min_mass_kg
    if not keep.any():
        return None
    along, cross = frame.to_track(points[keep, 0], points[keep, 1])
    log_mass = np.log10(masses[keep])
    find_along, find_cross = frame.to_track(np.array([f.lat_deg for f in finds]), np.array([f.lon_deg for f in finds]))
    along_offsets, cross_offsets = [], []
    for find, a, c in zip(finds, find_along, find_cross):
        similar = np.abs(log_mass - math.log10(find.mass_kg)) < mass_window_dex
        if similar.sum() >= 10:
            along_offsets.append(float(np.median(along[similar])) - a)
            cross_offsets.append(float(np.median(cross[similar])) - c)
    return MassAndPosition(
        n_finds=len(finds),
        found_median_mass_kg=float(np.median([f.mass_kg for f in finds])),
        model_median_mass_kg=float(np.median(masses[keep])),
        along_offset_km=float(np.median(along_offsets)) if along_offsets else float("nan"),
        cross_offset_km=float(np.median(cross_offsets)) if cross_offsets else float("nan"),
    )
