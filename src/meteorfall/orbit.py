"""Pre-encounter heliocentric orbit from the observed entry (thesis Sec. 5).

The observed trajectory is reduced to a geocentric radiant and speed with
the method of Ceplecha (1987), as in Brown et al. (2019):

1. Entry velocity along the observed chord, in the Earth-fixed frame.
2. Earth-rotation correction: the rotation velocity omega x r at the start
   point is added to the velocity vector, giving the inertial velocity
   (speed v_c, "corrected" radiant).
3. Geocentric speed outside Earth's potential, v_g = sqrt(v_c^2 - 2 GM / r).
4. Zenith attraction: Earth's gravity bends the approach hyperbola towards
   the zenith, so the radiant is moved away from the zenith by
   dz = 2 atan((v_c - v_g) / (v_c + v_g) tan(z_c / 2)).
5. The geocentric velocity (v_g along the geocentric radiant) plus Earth's
   heliocentric velocity gives the heliocentric velocity. The meteoroid is
   placed at the Earth's centre (Ceplecha 1987, Eqs. 41 and 48, where the
   node is the solar longitude). The state is converted to Keplerian
   elements with the Sun's GM.

The thesis code (``orbit_elem.m``) applied step 2 to the speed only,
skipped step 4 (review finding R12) and placed the meteoroid at the start
point of the trajectory (R16). At Hamburg's inclination of 0.6 deg, that
offset of ~6400 km moves the node by 0.09 deg.
"""

from dataclasses import dataclass
import math

import numpy as np

from .cases import FallObservation, TrajectoryUncertainty
from .constants import AU_KM, GM_EARTH, MU_SUN_KM3_S2, OMEGA_EARTH
from .frames import EarthEphemeris, ecef_to_gcrs_matrix, equatorial_to_ecliptic
from .kepler import KeplerianElements, state_to_elements
from .source_region import SourceRegionSummary, tisserand_jupiter


def geocentric_speed(speed_m_s: float, radius_m: float) -> float:
    """Speed outside Earth's gravity well, v_g = sqrt(v^2 - 2 GM / r) [m/s].

    Args:
        speed_m_s (float): Inertial (rotation-corrected) speed at ``radius_m`` [m/s].
        radius_m (float): Geocentric distance where the speed was measured [m].

    Returns:
        float: Geocentric speed [m/s].
    """
    return math.sqrt(speed_m_s * speed_m_s - 2.0 * GM_EARTH / radius_m)


def _right_ascension_declination(unit_vector: np.ndarray) -> tuple[float, float]:
    """Right ascension and declination [deg] of an equatorial unit vector."""
    ra = math.degrees(math.atan2(unit_vector[1], unit_vector[0])) % 360.0
    dec = math.degrees(math.asin(max(-1.0, min(1.0, unit_vector[2]))))
    return ra, dec


@dataclass(frozen=True)
class GeocentricRadiant:
    """Radiant and speeds of a fireball at each step of the reduction.

    Directions are unit vectors towards the radiant (opposite to the
    velocity) in the GCRS (equatorial J2000) frame.

    Attributes:
        apparent_direction (np.ndarray): From the Earth-fixed velocity.
        corrected_direction (np.ndarray): After the Earth-rotation correction.
        geocentric_direction (np.ndarray): After the zenith-attraction correction.
        position_gcrs_m (np.ndarray): Geocentric position of the start point [m].
        entry_speed_m_s (float): Observed speed, Earth-fixed frame [m/s].
        inertial_speed_m_s (float): Speed after the rotation correction, v_c [m/s].
        geocentric_speed_m_s (float): Speed outside Earth's potential, v_g [m/s].
        zenith_distance_deg (float): Zenith distance of the corrected radiant [deg].
        zenith_attraction_deg (float): Correction dz added to it [deg].
    """

    apparent_direction: np.ndarray
    corrected_direction: np.ndarray
    geocentric_direction: np.ndarray
    position_gcrs_m: np.ndarray
    entry_speed_m_s: float
    inertial_speed_m_s: float
    geocentric_speed_m_s: float
    zenith_distance_deg: float
    zenith_attraction_deg: float

    @property
    def apparent_ra_dec_deg(self) -> tuple[float, float]:
        """Apparent radiant (right ascension, declination) [deg]."""
        return _right_ascension_declination(self.apparent_direction)

    @property
    def geocentric_ra_dec_deg(self) -> tuple[float, float]:
        """Geocentric radiant (right ascension, declination) [deg]."""
        return _right_ascension_declination(self.geocentric_direction)

    @property
    def geocentric_velocity_m_s(self) -> np.ndarray:
        """Geocentric velocity before the encounter, GCRS [m/s]."""
        return -self.geocentric_speed_m_s * self.geocentric_direction


def zenith_attraction(inertial_speed: float, geocentric_speed_: float, zenith_distance_rad: float) -> float:
    """Zenith attraction dz [rad] (Ceplecha 1987, Eq. 32).

    Args:
        inertial_speed (float): Rotation-corrected entry speed v_c [m/s].
        geocentric_speed_ (float): Geocentric speed v_g [m/s].
        zenith_distance_rad (float): Zenith distance of the corrected radiant [rad].

    Returns:
        float: Angle by which the radiant moves away from the zenith [rad].
    """
    ratio = (inertial_speed - geocentric_speed_) / (inertial_speed + geocentric_speed_)
    return 2.0 * math.atan(ratio * math.tan(zenith_distance_rad / 2.0))


def geocentric_radiant(observation: FallObservation) -> GeocentricRadiant:
    """Reduce the observed entry to a geocentric radiant and speed (Ceplecha 1987).

    Args:
        observation (FallObservation): Observed trajectory, entry speed and epoch.

    Returns:
        GeocentricRadiant: Radiants and speeds of each reduction step.
    """
    to_gcrs = ecef_to_gcrs_matrix(observation.epoch_utc)
    r_ecef = observation.start_ecef
    v_ecef = observation.entry_speed_m_s * observation.direction_ecef
    rotation_velocity = np.cross([0.0, 0.0, OMEGA_EARTH], r_ecef)

    position = to_gcrs @ r_ecef
    v_inertial = to_gcrs @ (v_ecef + rotation_velocity)
    inertial_speed = float(np.linalg.norm(v_inertial))
    speed_outside = geocentric_speed(inertial_speed, float(np.linalg.norm(position)))

    apparent = -(to_gcrs @ v_ecef) / observation.entry_speed_m_s
    corrected = -v_inertial / inertial_speed
    zenith = position / np.linalg.norm(position)
    zenith_distance = math.acos(max(-1.0, min(1.0, float(corrected @ zenith))))
    delta_z = zenith_attraction(inertial_speed, speed_outside, zenith_distance)

    away_from_zenith = corrected - (corrected @ zenith) * zenith
    away_from_zenith /= np.linalg.norm(away_from_zenith)
    geocentric = math.cos(zenith_distance + delta_z) * zenith + math.sin(zenith_distance + delta_z) * away_from_zenith
    return GeocentricRadiant(
        apparent_direction=apparent,
        corrected_direction=corrected,
        geocentric_direction=geocentric,
        position_gcrs_m=position,
        entry_speed_m_s=observation.entry_speed_m_s,
        inertial_speed_m_s=inertial_speed,
        geocentric_speed_m_s=speed_outside,
        zenith_distance_deg=math.degrees(zenith_distance),
        zenith_attraction_deg=math.degrees(delta_z),
    )


def orbit_from_entry(observation: FallObservation, ephemeris: EarthEphemeris) -> KeplerianElements:
    """Heliocentric Keplerian elements of the meteoroid before the encounter.

    Analytic reduction of Ceplecha (1987): geocentric velocity at infinity
    plus Earth's heliocentric velocity, at the Earth's position.

    Args:
        observation (FallObservation): Observed trajectory, entry speed and epoch.
        ephemeris (EarthEphemeris): Earth ephemeris.

    Returns:
        KeplerianElements: Heliocentric elements in the J2000 ecliptic frame.
    """
    earth_state = ephemeris.state_heliocentric_ecliptic(observation.epoch_utc)
    return _heliocentric_elements(geocentric_radiant(observation), *earth_state)


def _heliocentric_elements(
    radiant: GeocentricRadiant, earth_position_km: np.ndarray, earth_velocity_km_s: np.ndarray
) -> KeplerianElements:
    """Elements of the geocentric velocity added to the Earth's heliocentric state."""
    velocity_km_s = equatorial_to_ecliptic(radiant.geocentric_velocity_m_s) / 1000.0 + earth_velocity_km_s
    return state_to_elements(earth_position_km, velocity_km_s, MU_SUN_KM3_S2)


@dataclass(frozen=True)
class OrbitSamples:
    """Heliocentric elements of Monte Carlo clones of an observed fall.

    Attributes:
        a_au (np.ndarray): Semi-major axis [AU].
        eccentricity (np.ndarray): Eccentricity.
        inclination_deg (np.ndarray): Inclination [deg].
        raan_deg (np.ndarray): Longitude of the ascending node [deg].
        argp_deg (np.ndarray): Argument of perihelion [deg].
        offsets (np.ndarray): Offsets drawn for each clone, shape (n, 3):
            radiant elevation [deg], radiant azimuth [deg], entry speed [m/s].
    """

    a_au: np.ndarray
    eccentricity: np.ndarray
    inclination_deg: np.ndarray
    raan_deg: np.ndarray
    argp_deg: np.ndarray
    offsets: np.ndarray

    @property
    def perihelion_au(self) -> np.ndarray:
        """Perihelion distance q [AU]."""
        return self.a_au * (1.0 - self.eccentricity)

    @property
    def aphelion_au(self) -> np.ndarray:
        """Aphelion distance Q [AU]."""
        return self.a_au * (1.0 + self.eccentricity)

    @property
    def tisserand(self) -> np.ndarray:
        """Tisserand parameter with respect to Jupiter."""
        return tisserand_jupiter(self.a_au, self.eccentricity, np.radians(self.inclination_deg))

    def columns(self) -> dict[str, np.ndarray]:
        """All quantities by short name: a, e, i, raan, argp, q, Q, T_J."""
        return {
            "a": self.a_au,
            "e": self.eccentricity,
            "i": self.inclination_deg,
            "raan": self.raan_deg,
            "argp": self.argp_deg,
            "q": self.perihelion_au,
            "Q": self.aphelion_au,
            "T_J": self.tisserand,
        }

    def statistics(self) -> dict[str, tuple[float, float]]:
        """Median and robust spread of each quantity in :meth:`columns`.

        The spread is 1.4826 times the median absolute deviation, which equals the standard deviation for
        normally distributed clones but ignores a few outliers. The angles (raan, argp) are taken on the
        circle: at very low inclination a few clones cross i = 0, where the node and the perihelion argument
        jump by 180 deg; a plain standard deviation would report degrees where the real spread is
        hundredths.
        """
        return {name: _robust_statistics(x, circular=name in ("raan", "argp")) for name, x in self.columns().items()}

    def source_region(self) -> SourceRegionSummary:
        """NEO groups, belt zones and T_J of the clones."""
        return SourceRegionSummary.from_elements(self.a_au, self.eccentricity, np.radians(self.inclination_deg))


def _robust_statistics(values: np.ndarray, circular: bool = False) -> tuple[float, float]:
    """Median and 1.4826 x median absolute deviation; for angles [deg], on the circle around the circular mean."""
    values = np.asarray(values, dtype=float)
    if not circular:
        median = float(np.median(values))
        return median, float(1.4826 * np.median(np.abs(values - median)))
    radians = np.radians(values)
    centre = math.degrees(math.atan2(np.mean(np.sin(radians)), np.mean(np.cos(radians))))
    deviation = (values - centre + 180.0) % 360.0 - 180.0
    offset = float(np.median(deviation))
    return (centre + offset) % 360.0, float(1.4826 * np.median(np.abs(deviation - offset)))


def orbit_monte_carlo(
    observation: FallObservation,
    uncertainty: TrajectoryUncertainty,
    ephemeris: EarthEphemeris,
    n_samples: int = 10000,
    seed: int = 0,
) -> OrbitSamples:
    """Orbits of clones of the fall with the radiant and speed drawn from their uncertainty.

    Each clone keeps the end point and the start height, turns the radiant by
    Gaussian offsets in elevation and azimuth, and changes the entry speed
    (:meth:`FallObservation.with_offsets`). Every clone is reduced with
    :func:`orbit_from_entry`.

    Args:
        observation (FallObservation): Nominal observation.
        uncertainty (TrajectoryUncertainty): One-sigma uncertainties.
        ephemeris (EarthEphemeris): Earth ephemeris.
        n_samples (int): Number of clones.
        seed (int): Random seed.

    Returns:
        OrbitSamples: Elements of the clones.
    """
    sigma = np.array([uncertainty.slope_deg, uncertainty.azimuth_deg, uncertainty.speed_m_s])
    offsets = np.random.default_rng(seed).standard_normal((n_samples, 3)) * sigma
    earth_state = ephemeris.state_heliocentric_ecliptic(observation.epoch_utc)
    elements = np.empty((n_samples, 5))
    for k, (slope, azimuth, speed) in enumerate(offsets):
        clone = observation.with_offsets(slope, azimuth, speed)
        orbit = _heliocentric_elements(geocentric_radiant(clone), *earth_state)
        elements[k] = (
            orbit.semi_major_axis_km / AU_KM,
            orbit.eccentricity,
            orbit.inclination_rad,
            orbit.raan_rad,
            orbit.argument_of_periapsis_rad,
        )
    return OrbitSamples(
        a_au=elements[:, 0],
        eccentricity=elements[:, 1],
        inclination_deg=np.degrees(elements[:, 2]),
        raan_deg=np.degrees(elements[:, 3]) % 360.0,
        argp_deg=np.degrees(elements[:, 4]) % 360.0,
        offsets=offsets,
    )
