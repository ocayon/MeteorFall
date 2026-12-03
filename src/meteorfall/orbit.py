"""Pre-encounter heliocentric orbit from the observed entry (thesis Sec. 5).

:func:`orbit_from_entry_thesis` reproduces ``orbit_elem.m`` (thesis Table 6,
"initial recording"): the speed is corrected for Earth's rotation and
gravity, the direction is the observed chord, and Earth's barycentric state
is added before converting to Keplerian elements with the Sun's GM.
"""

import math

import numpy as np

from .cases import FallObservation
from .constants import GM_EARTH_LEGACY, MU_SUN_KM3_S2, OMEGA_EARTH_LEGACY
from .frames import EarthEphemeris, ecef_to_gcrs_matrix, equatorial_to_ecliptic
from .kepler import KeplerianElements, state_to_elements


def orbit_from_entry_thesis(observation: FallObservation, ephemeris: EarthEphemeris) -> KeplerianElements:
    """Heliocentric elements as computed by the thesis code (``orbit_elem.m``).

    Steps:
        1. Velocity along the observed chord, magnitude ``entry_speed``, ECEF.
        2. Earth-rotation correction of the velocity at the start point; only
           its magnitude is kept.
        3. Geocentric speed v_g = sqrt(v^2 - 2 GM / |r_end|).
        4. Direction: chord between the two points in GCRS, rotated to the
           ecliptic; position: start point in the ecliptic.
        5. Add Earth's state relative to the Solar System barycentre and
           convert with the Sun's GM.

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
    rotation_speed = OMEGA_EARTH_LEGACY * np.linalg.norm(r_start) * math.cos(lat)
    velocity = velocity + rotation_speed * np.array([-math.sin(lon), math.cos(lon), 0.0])
    speed = float(np.linalg.norm(velocity))
    geocentric_speed = math.sqrt(speed * speed - 2.0 * GM_EARTH_LEGACY / np.linalg.norm(r_end))

    to_inertial = ecef_to_gcrs_matrix(observation.epoch_utc)
    start_ecliptic = equatorial_to_ecliptic(to_inertial @ r_start)
    end_ecliptic = equatorial_to_ecliptic(to_inertial @ r_end)
    chord = end_ecliptic - start_ecliptic

    earth_position_km, earth_velocity_km_s = ephemeris.state_ssb_ecliptic(observation.epoch_utc)
    position_km = start_ecliptic / 1000.0 + earth_position_km
    velocity_km_s = geocentric_speed * chord / np.linalg.norm(chord) / 1000.0 + earth_velocity_km_s
    return state_to_elements(position_km, velocity_km_s, MU_SUN_KM3_S2)
