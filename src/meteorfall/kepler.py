"""State vector to Keplerian elements (Curtis 2010, Algorithm 4.2).

Port of ``ICF2KEP_O.m`` (D. de la Torre Sangra, 2014) used by the thesis.
"""

from dataclasses import dataclass
import math

import numpy as np

from .constants import AU_KM_LEGACY


@dataclass(frozen=True)
class KeplerianElements:
    """Osculating Keplerian elements.

    Attributes:
        semi_major_axis_km (float): a [km] (semi-latus rectum for a parabola).
        eccentricity (float): e.
        inclination_rad (float): i [rad].
        raan_rad (float): Longitude of the ascending node Omega [rad].
        argument_of_periapsis_rad (float): omega [rad].
        true_anomaly_rad (float): nu [rad].
    """

    semi_major_axis_km: float
    eccentricity: float
    inclination_rad: float
    raan_rad: float
    argument_of_periapsis_rad: float
    true_anomaly_rad: float

    def semi_major_axis_au(self, au_km: float = AU_KM_LEGACY) -> float:
        """Semi-major axis in astronomical units."""
        return self.semi_major_axis_km / au_km

    def as_degrees(self, au_km: float = AU_KM_LEGACY) -> dict[str, float]:
        """Elements in AU and degrees, keyed a, e, i, raan, argp, nu."""
        return {
            "a": self.semi_major_axis_au(au_km),
            "e": self.eccentricity,
            "i": math.degrees(self.inclination_rad),
            "raan": math.degrees(self.raan_rad),
            "argp": math.degrees(self.argument_of_periapsis_rad),
            "nu": math.degrees(self.true_anomaly_rad),
        }


def state_to_elements(r_km: np.ndarray, v_km_s: np.ndarray, mu_km3_s2: float) -> KeplerianElements:
    """Convert an inertial state vector to Keplerian elements.

    Args:
        r_km (np.ndarray): Position [km].
        v_km_s (np.ndarray): Velocity [km/s].
        mu_km3_s2 (float): Gravitational parameter of the central body [km^3/s^2].

    Returns:
        KeplerianElements: The osculating elements.
    """
    r = np.asarray(r_km, dtype=float)
    v = np.asarray(v_km_s, dtype=float)
    two_pi = 2.0 * math.pi
    rn = float(np.linalg.norm(r))
    vn = float(np.linalg.norm(v))
    vr = float(r @ v) / rn

    h = np.cross(r, v)
    hn = float(np.linalg.norm(h))

    e = ((vn * vn - mu_km3_s2 / rn) * r - rn * vr * v) / mu_km3_s2
    ecc = float(np.linalg.norm(e))

    sma = hn * hn / mu_km3_s2 / (1.0 - ecc * ecc) if ecc != 1.0 else hn * hn / mu_km3_s2
    inc = math.acos(h[2] / hn)

    inclined = 0.0 < inc < math.pi
    n = np.array([-h[1], h[0], 0.0]) if inclined else np.array([1.0, 0.0, 0.0])
    nn = float(np.linalg.norm(n))

    raan = math.acos(n[0] / nn)
    if n[1] < 0.0:
        raan = two_pi - raan

    if inclined and ecc > 0.0:
        argp = math.acos(float(n @ e) / (nn * ecc))
        if e[2] < 0.0:
            argp = two_pi - argp
    elif ecc > 0.0:
        argp = math.atan2(e[1], e[0])
        if h[2] < 0.0:
            argp = two_pi - argp
    else:
        argp = 0.0

    if ecc > 0.0:
        cos_nu = min(1.0, max(-1.0, float(e @ r) / (ecc * rn)))
        nu = math.acos(cos_nu)
        if vr < 0.0:
            nu = two_pi - nu
    elif inclined:
        nu = math.acos(float(n @ r) / (nn * rn))
        if float(n @ v) > 0.0:
            nu = two_pi - nu
    else:
        nu = math.acos(r[0] / rn)
        if v[0] > 0.0:
            nu = two_pi - nu

    if ecc < 1.0:
        nu = nu % two_pi
    else:
        nu = (nu + math.pi) % two_pi - math.pi

    return KeplerianElements(sma, ecc, inc, raan, argp, nu)
