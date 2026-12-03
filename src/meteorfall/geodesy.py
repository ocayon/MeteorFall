"""WGS 84 geodetic <-> ECEF conversions and ENU vector rotation.

The scalar functions use plain floats because they are called inside the
ODE right-hand side; the ``*_array`` variants are vectorised.
"""

import math

import numpy as np

from .constants import WGS84_A, WGS84_F

_A = WGS84_A
_F = WGS84_F
_B = _A * (1.0 - _F)
_E2 = _F * (2.0 - _F)
_EP2 = (_A * _A - _B * _B) / (_B * _B)
_A2_MINUS_B2 = _A * _A - _B * _B


def lla_to_ecef(lat_deg: float, lon_deg: float, h_m: float) -> np.ndarray:
    """Convert geodetic coordinates to ECEF position.

    Args:
        lat_deg (float): Geodetic latitude [deg].
        lon_deg (float): Longitude [deg].
        h_m (float): Height above the ellipsoid [m].

    Returns:
        np.ndarray: ECEF position [x, y, z] [m].
    """
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sin_lat = math.sin(lat)
    n = _A / math.sqrt(1.0 - _E2 * sin_lat * sin_lat)
    return np.array(
        [
            (n + h_m) * math.cos(lat) * math.cos(lon),
            (n + h_m) * math.cos(lat) * math.sin(lon),
            (n * (1.0 - _E2) + h_m) * sin_lat,
        ]
    )


def ecef_to_lla(x: float, y: float, z: float) -> tuple[float, float, float]:
    """Convert an ECEF position to geodetic coordinates (closed form, Heikkinen 1982).

    Args:
        x (float): ECEF x [m].
        y (float): ECEF y [m].
        z (float): ECEF z [m].

    Returns:
        tuple[float, float, float]: Latitude [deg], longitude [deg], height [m].
    """
    p2 = x * x + y * y
    p = math.sqrt(p2)
    z2 = z * z
    f_ = 54.0 * _B * _B * z2
    g = p2 + (1.0 - _E2) * z2 - _E2 * _A2_MINUS_B2
    c = _E2 * _E2 * f_ * p2 / (g * g * g)
    s = (1.0 + c + math.sqrt(c * c + 2.0 * c)) ** (1.0 / 3.0)
    k = s + 1.0 + 1.0 / s
    pp = f_ / (3.0 * k * k * g * g)
    q = math.sqrt(1.0 + 2.0 * _E2 * _E2 * pp)
    r0 = -pp * _E2 * p / (1.0 + q) + math.sqrt(
        0.5 * _A * _A * (1.0 + 1.0 / q) - pp * (1.0 - _E2) * z2 / (q * (1.0 + q)) - 0.5 * pp * p2
    )
    t = p - _E2 * r0
    u = math.sqrt(t * t + z2)
    v = math.sqrt(t * t + (1.0 - _E2) * z2)
    z0 = _B * _B * z / (_A * v)
    h = u * (1.0 - _B * _B / (_A * v))
    lat = math.atan2(z + _EP2 * z0, p)
    lon = math.atan2(y, x)
    return math.degrees(lat), math.degrees(lon), h


def geodetic_height(x: float, y: float, z: float) -> float:
    """Return only the height above the WGS 84 ellipsoid [m] of an ECEF point."""
    return ecef_to_lla(x, y, z)[2]


def ecef_to_lla_array(r: np.ndarray) -> np.ndarray:
    """Vectorised :func:`ecef_to_lla` for an (n, 3) array; returns (n, 3) [deg, deg, m]."""
    r = np.atleast_2d(np.asarray(r, dtype=float))
    return np.array([ecef_to_lla(*row) for row in r])


def enu_to_ecef_vector(east: float, north: float, up: float, lat_deg: float, lon_deg: float) -> np.ndarray:
    """Rotate a vector from the local East-North-Up frame to ECEF axes.

    Args:
        east (float): East component.
        north (float): North component.
        up (float): Up component.
        lat_deg (float): Geodetic latitude of the ENU origin [deg].
        lon_deg (float): Longitude of the ENU origin [deg].

    Returns:
        np.ndarray: Vector [x, y, z] in ECEF axes.
    """
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sl, cl = math.sin(lat), math.cos(lat)
    so, co = math.sin(lon), math.cos(lon)
    return np.array(
        [
            -so * east - sl * co * north + cl * co * up,
            co * east - sl * so * north + cl * so * up,
            cl * north + sl * up,
        ]
    )


def ecef_to_enu_vector(vector: np.ndarray, lat_deg: float, lon_deg: float) -> np.ndarray:
    """Rotate a vector from ECEF axes to the local East-North-Up frame.

    Args:
        vector (np.ndarray): Vector [x, y, z] in ECEF axes.
        lat_deg (float): Geodetic latitude of the ENU origin [deg].
        lon_deg (float): Longitude of the ENU origin [deg].

    Returns:
        np.ndarray: Vector [east, north, up].
    """
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    sl, cl = math.sin(lat), math.cos(lat)
    so, co = math.sin(lon), math.cos(lon)
    x, y, z = vector
    return np.array(
        [
            -so * x + co * y,
            -sl * co * x - sl * so * y + cl * z,
            cl * co * x + cl * so * y + sl * z,
        ]
    )
