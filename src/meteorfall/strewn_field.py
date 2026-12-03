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
