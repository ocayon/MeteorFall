"""Physical constants.

Names ending in ``_LEGACY`` reproduce the values hard-coded in the 2020
thesis MATLAB code; the others are current reference values.
"""

import math

# Earth gravity
G_LEGACY = 6.67e-11  # [m^3 kg^-1 s^-2]
M_EARTH_LEGACY = 5.9722e24  # [kg]
GM_EARTH_LEGACY = G_LEGACY * M_EARTH_LEGACY  # [m^3 s^-2]
GM_EARTH = 3.986004418e14  # [m^3 s^-2] (IERS 2010)

# Earth rotation
OMEGA_EARTH_LEGACY = 2.0 * math.pi / (24.0 * 3600.0)  # [rad/s] solar day
OMEGA_EARTH = 7.292115e-5  # [rad/s] sidereal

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
