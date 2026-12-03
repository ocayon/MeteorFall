"""Keplerian elements: state-vector conversions and two-body propagation (Curtis 2010).

:func:`state_to_elements` is a port of ``ICF2KEP_O.m`` (D. de la Torre
Sangra, 2014) used by the thesis (Algorithm 4.2). :func:`elements_to_state`
is its inverse (Algorithm 4.5), and :func:`propagate_two_body` moves a body
along a fixed ellipse with Kepler's equation. The inverse and the
propagation are two-body only: they serve to draw orbits and animate
markers, not to replace an N-body integration.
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


# Inverse conversion and two-body propagation (visualisation only) -----------


def perifocal_to_inertial_matrix(elements: KeplerianElements) -> np.ndarray:
    """Rotation from the perifocal frame (P, Q, W) to the reference frame of the elements.

    Args:
        elements (KeplerianElements): Orbit orientation (Omega, i, omega).

    Returns:
        np.ndarray: 3x3 matrix whose columns are the perifocal unit vectors
        P (towards periapsis), Q (90 deg ahead in the orbit plane) and W
        (orbit normal), expressed in the reference frame.
    """
    cos_raan, sin_raan = math.cos(elements.raan_rad), math.sin(elements.raan_rad)
    cos_inc, sin_inc = math.cos(elements.inclination_rad), math.sin(elements.inclination_rad)
    cos_argp, sin_argp = math.cos(elements.argument_of_periapsis_rad), math.sin(elements.argument_of_periapsis_rad)
    return np.array(
        [
            [
                cos_raan * cos_argp - sin_raan * sin_argp * cos_inc,
                -cos_raan * sin_argp - sin_raan * cos_argp * cos_inc,
                sin_raan * sin_inc,
            ],
            [
                sin_raan * cos_argp + cos_raan * sin_argp * cos_inc,
                -sin_raan * sin_argp + cos_raan * cos_argp * cos_inc,
                -cos_raan * sin_inc,
            ],
            [sin_argp * sin_inc, cos_argp * sin_inc, cos_inc],
        ]
    )


def semi_latus_rectum_km(elements: KeplerianElements) -> float:
    """Semi-latus rectum p [km] of the conic (a for a parabola, see :class:`KeplerianElements`)."""
    if elements.eccentricity == 1.0:
        return elements.semi_major_axis_km
    return elements.semi_major_axis_km * (1.0 - elements.eccentricity**2)


def positions_at_true_anomalies(elements: KeplerianElements, true_anomaly_rad: np.ndarray) -> np.ndarray:
    """Positions on the conic of ``elements`` at the given true anomalies (two-body, visualisation only).

    Args:
        elements (KeplerianElements): Orbit size, shape and orientation; its
            own true anomaly is ignored.
        true_anomaly_rad (np.ndarray): True anomalies nu [rad], shape (n,).

    Returns:
        np.ndarray: Positions [km], shape (n, 3), in the reference frame of the elements.
    """
    nu = np.atleast_1d(np.asarray(true_anomaly_rad, dtype=float))
    radius = semi_latus_rectum_km(elements) / (1.0 + elements.eccentricity * np.cos(nu))
    perifocal = np.stack([radius * np.cos(nu), radius * np.sin(nu), np.zeros_like(nu)], axis=1)
    return perifocal @ perifocal_to_inertial_matrix(elements).T


def elements_to_state(elements: KeplerianElements, mu_km3_s2: float) -> tuple[np.ndarray, np.ndarray]:
    """Convert Keplerian elements to a state vector (inverse of :func:`state_to_elements`).

    Works for elliptic, parabolic and hyperbolic conics (Curtis 2010,
    Algorithm 4.5). Two-body only.

    Args:
        elements (KeplerianElements): Osculating elements.
        mu_km3_s2 (float): Gravitational parameter of the central body [km^3/s^2].

    Returns:
        tuple[np.ndarray, np.ndarray]: Position [km] and velocity [km/s].
    """
    nu = elements.true_anomaly_rad
    p = semi_latus_rectum_km(elements)
    e = elements.eccentricity
    radius = p / (1.0 + e * math.cos(nu))
    position_perifocal = np.array([radius * math.cos(nu), radius * math.sin(nu), 0.0])
    velocity_perifocal = math.sqrt(mu_km3_s2 / p) * np.array([-math.sin(nu), e + math.cos(nu), 0.0])
    rotation = perifocal_to_inertial_matrix(elements)
    return rotation @ position_perifocal, rotation @ velocity_perifocal


def mean_motion_rad_s(elements: KeplerianElements, mu_km3_s2: float) -> float:
    """Mean motion n = sqrt(mu / a^3) [rad/s] of an elliptic orbit."""
    if not 0.0 <= elements.eccentricity < 1.0:
        raise ValueError(f"mean motion needs an elliptic orbit, got e = {elements.eccentricity}")
    return math.sqrt(mu_km3_s2 / elements.semi_major_axis_km**3)


def orbital_period_s(elements: KeplerianElements, mu_km3_s2: float) -> float:
    """Period [s] of an elliptic orbit."""
    return 2.0 * math.pi / mean_motion_rad_s(elements, mu_km3_s2)


def mean_anomaly_from_true(true_anomaly_rad: float, eccentricity: float) -> float:
    """Mean anomaly M [rad] in [0, 2 pi) of an elliptic orbit at true anomaly nu."""
    eccentric_anomaly = 2.0 * math.atan(
        math.sqrt((1.0 - eccentricity) / (1.0 + eccentricity)) * math.tan(true_anomaly_rad / 2.0)
    )
    return (eccentric_anomaly - eccentricity * math.sin(eccentric_anomaly)) % (2.0 * math.pi)


def solve_kepler_equation(
    mean_anomaly_rad: np.ndarray, eccentricity: float, tolerance_rad: float = 1e-13, max_iterations: int = 50
) -> np.ndarray:
    """Eccentric anomaly E from Kepler's equation M = E - e sin E (elliptic, Newton's method).

    Args:
        mean_anomaly_rad (np.ndarray): Mean anomalies M [rad].
        eccentricity (float): e, 0 <= e < 1.
        tolerance_rad (float): Convergence tolerance on E [rad].
        max_iterations (int): Newton iterations before giving up.

    Returns:
        np.ndarray: Eccentric anomalies E [rad], in [0, 2 pi).

    Raises:
        RuntimeError: If Newton's method does not converge.
    """
    mean_anomaly = np.mod(np.asarray(mean_anomaly_rad, dtype=float), 2.0 * math.pi)
    eccentric_anomaly = np.full_like(mean_anomaly, math.pi) if eccentricity > 0.8 else mean_anomaly.copy()
    for _ in range(max_iterations):
        step = (eccentric_anomaly - eccentricity * np.sin(eccentric_anomaly) - mean_anomaly) / (
            1.0 - eccentricity * np.cos(eccentric_anomaly)
        )
        eccentric_anomaly = eccentric_anomaly - step
        if np.all(np.abs(step) < tolerance_rad):
            return eccentric_anomaly
    raise RuntimeError(f"Kepler's equation did not converge for e = {eccentricity}")


def propagate_two_body(elements: KeplerianElements, mu_km3_s2: float, time_offsets_s: np.ndarray) -> np.ndarray:
    """Positions on a fixed elliptic orbit at times relative to the epoch of the elements.

    Advances the mean anomaly with the mean motion and solves Kepler's
    equation. This is two-body motion around one central body with no
    perturbations, for visualisation only; it is not an N-body integration.

    Args:
        elements (KeplerianElements): Elliptic elements at the epoch.
        mu_km3_s2 (float): Gravitational parameter of the central body [km^3/s^2].
        time_offsets_s (np.ndarray): Times relative to the epoch [s], negative before it.

    Returns:
        np.ndarray: Positions [km], shape (n, 3), in the reference frame of the elements.
    """
    e = elements.eccentricity
    mean_anomaly = mean_anomaly_from_true(elements.true_anomaly_rad, e) + mean_motion_rad_s(
        elements, mu_km3_s2
    ) * np.atleast_1d(np.asarray(time_offsets_s, dtype=float))
    eccentric_anomaly = solve_kepler_equation(mean_anomaly, e)
    true_anomaly = 2.0 * np.arctan2(
        math.sqrt(1.0 + e) * np.sin(eccentric_anomaly / 2.0), math.sqrt(1.0 - e) * np.cos(eccentric_anomaly / 2.0)
    )
    return positions_at_true_anomalies(elements, true_anomaly)
