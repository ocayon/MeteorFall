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

from .cases import FallObservation
from .constants import GM_EARTH, MU_SUN_KM3_S2, OMEGA_EARTH
from .frames import EarthEphemeris, ecef_to_gcrs_matrix, equatorial_to_ecliptic
from .kepler import KeplerianElements, state_to_elements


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
    radiant = geocentric_radiant(observation)
    earth_position_km, earth_velocity_km_s = ephemeris.state_heliocentric_ecliptic(observation.epoch_utc)
    velocity_km_s = equatorial_to_ecliptic(radiant.geocentric_velocity_m_s) / 1000.0 + earth_velocity_km_s
    return state_to_elements(earth_position_km, velocity_km_s, MU_SUN_KM3_S2)
