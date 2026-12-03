"""Pre-encounter heliocentric orbit from the observed entry (thesis Sec. 5).

:func:`orbit_from_entry` follows ``orbit_elem.m`` (thesis Table 6,
"initial recording"): the speed is corrected for Earth's rotation and
gravity, the direction is the observed chord, and Earth's heliocentric state
is added before converting to Keplerian elements with the Sun's GM.
"""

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


def orbit_from_entry(observation: FallObservation, ephemeris: EarthEphemeris) -> KeplerianElements:
    """Heliocentric elements from the observed entry (thesis ``orbit_elem.m``).

    Steps:
        1. Velocity along the observed chord, magnitude ``entry_speed``, ECEF.
        2. Earth-rotation correction of the velocity at the start point; only
           its magnitude is kept.
        3. Geocentric speed v_g = sqrt(v^2 - 2 GM / |r_start|), at the point
           where the entry speed was measured.
        4. Direction: chord between the two points in GCRS, rotated to the
           ecliptic; position: start point in the ecliptic.
        5. Add Earth's heliocentric state and convert with the Sun's GM.

    Args:
        observation (FallObservation): Observed trajectory and epoch.
        ephemeris (EarthEphemeris): Earth ephemeris.

    Returns:
        KeplerianElements: Heliocentric elements.
    """
    r_start = observation.start_ecef
    r_end = observation.end_ecef
    velocity = observation.entry_speed_m_s * observation.direction_ecef

    lat, lon = math.radians(observation.start_lat_deg), math.radians(observation.start_lon_deg)
    rotation_speed = OMEGA_EARTH * np.linalg.norm(r_start) * math.cos(lat)
    velocity = velocity + rotation_speed * np.array([-math.sin(lon), math.cos(lon), 0.0])
    speed = float(np.linalg.norm(velocity))
    speed_outside = geocentric_speed(speed, float(np.linalg.norm(r_start)))

    to_inertial = ecef_to_gcrs_matrix(observation.epoch_utc)
    start_ecliptic = equatorial_to_ecliptic(to_inertial @ r_start)
    end_ecliptic = equatorial_to_ecliptic(to_inertial @ r_end)
    chord = end_ecliptic - start_ecliptic

    earth_position_km, earth_velocity_km_s = ephemeris.state_heliocentric_ecliptic(observation.epoch_utc)
    position_km = start_ecliptic / 1000.0 + earth_position_km
    velocity_km_s = speed_outside * chord / np.linalg.norm(chord) / 1000.0 + earth_velocity_km_s
    return state_to_elements(position_km, velocity_km_s, MU_SUN_KM3_S2)
