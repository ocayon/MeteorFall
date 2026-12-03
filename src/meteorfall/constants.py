"""Physical constants.

The 2020 thesis code used G * M_E = 6.67e-11 * 5.9722e24 m^3 s^-2 and a
rotation rate of 2 pi / 86400 rad/s (solar day); see the tag
``thesis-reproduction``. ``AU_KM_LEGACY`` is its astronomical unit.
"""

import math

# Earth gravity and rotation
GM_EARTH = 3.986004418e14  # [m^3 s^-2] (IERS 2010)
OMEGA_EARTH = 7.292115e-5  # [rad/s] sidereal (WGS 84)

# WGS 84 ellipsoid
WGS84_A = 6378137.0  # [m]
WGS84_F = 1.0 / 298.257223563

# Sun and astronomical unit
MU_SUN_KM3_S2 = 1.32712440018e11  # [km^3 s^-2]
AU_KM_LEGACY = 1.49597870691e8  # [km]
AU_KM = 1.495978707e8  # [km] (IAU 2012)

# Mean obliquity of the ecliptic at J2000 (IAU 1980 / Meeus), 84381.448 arcsec
OBLIQUITY_J2000_RAD = math.radians(84381.448 / 3600.0)

# Air
R_AIR = 287.058  # [J kg^-1 K^-1] (value used for the speed of sound)
GAMMA_AIR = 1.4
G0 = 9.80665  # [m/s^2]
