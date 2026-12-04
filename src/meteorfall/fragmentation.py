"""Discrete fragmentation event (thesis Sec. 4.9).

At a breakup the parent splits into two fragments and a dust cloud:

* masses: the primary takes U(0.5, 1) of the parent mass, the secondary
  U(0, 1) of the rest, and the dust (not integrated further) the remainder;
* strengths: S_child = S_parent (m_parent / m_child)^alpha (Weibull scaling);
* velocities: the secondary gets a lateral velocity perpendicular to the
  parent's velocity relative to the air, V_T = V_hat sqrt(rho_a / rho_m) V,
  with V the parent's air speed and V_hat the larger of the value of
  Laurence, Parziale & Deiterding (2012) at (r2/r1, Ma) and the
  Passey-Melosh cloud-dispersion floor sqrt(C), C drawn per fragment (see
  :mod:`.separation`); the primary's velocity follows from conservation of
  momentum, with the dust keeping the parent velocity.
"""

from dataclasses import dataclass
import math

import numpy as np

from .constants import GAMMA_AIR, R_AIR
from .randomness import RandomSource
from .separation import dispersion_constant, separation_velocity_with_floor


@dataclass(frozen=True)
class Fragment:
    """A fragment at the start of its integration.

    Attributes:
        fragment_id (str): Lineage id: "1" is the initial body, "12" the second
            child of "1", and so on.
        time_s (float): Time since the first trajectory point [s].
        state (np.ndarray): [x, y, z, vx, vy, vz, m] in ECEF [m, m/s, kg].
        strength_pa (float): Aerodynamic strength (breakup dynamic pressure) [Pa].
        drag_factor (float): Factor on the shape-density coefficient K for this
            fragment (its shape); 1 for the calibrated K.
        trigger_height_m (float): Height at which the fragment breaks up whatever
            its dynamic pressure [m]; -inf for none (used for observed events).
    """

    fragment_id: str
    time_s: float
    state: np.ndarray
    strength_pa: float
    drag_factor: float = 1.0
    trigger_height_m: float = -math.inf


@dataclass(frozen=True)
class BreakupConditions:
    """Flow conditions at the breakup point.

    Attributes:
        air_density (float): Air density [kg/m^3].
        air_temperature (float): Air temperature [K].
        wind_velocity (tuple[float, float, float]): Wind velocity in the frame of
            the fragment states (ECEF) [m/s]; the separation speed and the Mach
            number use the parent's velocity relative to the air.
    """

    air_density: float
    air_temperature: float
    wind_velocity: tuple[float, float, float] = (0.0, 0.0, 0.0)


def lateral_direction(velocity: np.ndarray, random: RandomSource) -> np.ndarray:
    """Unit vector perpendicular to ``velocity`` with a uniformly random azimuth.

    The azimuth is drawn from U(0, 2 pi) in an orthonormal basis of the plane
    perpendicular to the velocity, so no lateral direction is preferred.

    Args:
        velocity (np.ndarray): Parent velocity (any frame).
        random (RandomSource): Source of uniform random numbers (one draw).

    Returns:
        np.ndarray: Unit vector perpendicular to ``velocity``.
    """
    along = velocity / np.linalg.norm(velocity)
    helper = np.array([0.0, 0.0, 1.0]) if abs(along[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    first = np.cross(along, helper)
    first /= np.linalg.norm(first)
    second = np.cross(along, first)
    azimuth = 2.0 * math.pi * random.uniform()
    return math.cos(azimuth) * first + math.sin(azimuth) * second


def separation_kick(
    velocity: np.ndarray,
    radius_ratio: float,
    conditions: BreakupConditions,
    bulk_density: float,
    random: RandomSource,
) -> np.ndarray:
    """Lateral velocity given to a fragment at a breakup [m/s].

    V_T = V_hat sqrt(rho_a / rho_m) V, with V the parent's speed relative to
    the air and V_hat = max(V_hat_LD(r2/r1, Ma), sqrt(C))
    (:func:`~meteorfall.separation.separation_velocity_with_floor`). The
    direction is perpendicular to the parent's air-relative velocity, at a
    uniformly random azimuth. Random draws, in order: the azimuth, then C.

    Args:
        velocity (np.ndarray): Parent velocity (ECEF) [m/s].
        radius_ratio (float): Radius of the fragment over that of the reference body.
        conditions (BreakupConditions): Flow conditions at the breakup.
        bulk_density (float): Meteoroid bulk density [kg/m^3].
        random (RandomSource): Source of uniform random numbers (two draws).

    Returns:
        np.ndarray: Velocity to add to the parent velocity [m/s].
    """
    air_velocity = velocity - np.asarray(conditions.wind_velocity, dtype=float)
    air_speed = float(np.linalg.norm(air_velocity))
    mach = air_speed / math.sqrt(GAMMA_AIR * R_AIR * conditions.air_temperature)
    direction = lateral_direction(air_velocity, random)
    normalised_speed = separation_velocity_with_floor(radius_ratio, mach, dispersion_constant(random.uniform()))
    return normalised_speed * math.sqrt(conditions.air_density / bulk_density) * air_speed * direction


def split_in_two(
    parent: Fragment,
    conditions: BreakupConditions,
    bulk_density: float,
    strength_scaling_exponent: float,
    random: RandomSource,
) -> list[Fragment]:
    """Split a fragment into a primary, a secondary and dust.

    Random draws, in order: primary mass fraction, secondary mass fraction,
    the azimuth of the lateral velocity and the dispersion constant C
    (:func:`separation_kick`).

    Args:
        parent (Fragment): The fragment at the breakup point.
        conditions (BreakupConditions): Air density and temperature at the breakup.
        bulk_density (float): Meteoroid bulk density [kg/m^3].
        strength_scaling_exponent (float): alpha of the strength scaling.
        random (RandomSource): Source of uniform random numbers.

    Returns:
        list[Fragment]: [primary, secondary]. The dust is not returned.
    """
    position = parent.state[:3]
    velocity = parent.state[3:6]
    mass = parent.state[6]

    mass_primary = 0.5 * mass * random.uniform() + 0.5 * mass
    mass_secondary = (mass - mass_primary) * random.uniform()
    mass_dust = mass - mass_primary - mass_secondary

    radius_ratio = (mass_secondary / mass_primary) ** (1.0 / 3.0)
    velocity_secondary = velocity + separation_kick(velocity, radius_ratio, conditions, bulk_density, random)

    momentum_others = mass_secondary * velocity_secondary + mass_dust * velocity
    velocity_primary = (mass * velocity - momentum_others) / mass_primary

    children = []
    for index, (child_mass, child_velocity) in enumerate(
        ((mass_primary, velocity_primary), (mass_secondary, velocity_secondary)), start=1
    ):
        strength = parent.strength_pa * (mass / child_mass) ** strength_scaling_exponent
        state = np.concatenate([position, child_velocity, [child_mass]])
        children.append(Fragment(f"{parent.fragment_id}{index}", parent.time_s, state, strength))
    return children


# Event model ----------------------------------------------------------------


@dataclass(frozen=True)
class FragmentationEvent:
    """A fragmentation of the main body, as observed in a fireball light curve.

    The main body breaks when its dynamic pressure reaches
    ``dynamic_pressure_pa`` or when it descends through ``height_m``,
    whichever comes first; an event observed in a light curve is best
    anchored to its height (pressure ``math.inf``). It releases a fraction of its mass as dust (which
    ablates at once and makes the flare), sheds a fraction as fragments, and
    keeps the rest. A terminal event destroys the main body: everything that is
    not dust becomes fragments. Fractions are drawn uniformly from their ranges.

    Attributes:
        dynamic_pressure_pa (float): Dynamic pressure at the start of the event [Pa].
        dust_fraction (tuple[float, float]): Range of the fraction of the main
            body's mass released as dust.
        fragment_fraction (tuple[float, float]): Range of the fraction shed as
            fragments (ignored for a terminal event).
        n_fragments (int): Number of fragments shed.
        mass_index (float): s of the cumulative mass distribution of the shed
            fragments, N(>m) proportional to m^-s.
        terminal (bool): The main body does not survive the event.
        height_m (float | None): Height of the event [m]; None for a purely
            pressure-triggered event.
    """

    dynamic_pressure_pa: float
    dust_fraction: tuple[float, float]
    fragment_fraction: tuple[float, float]
    n_fragments: int
    mass_index: float = 1.0
    terminal: bool = False
    height_m: float | None = None

    @property
    def trigger_height_m(self) -> float:
        """Height trigger for the integrator [m] (-inf when the event has no height)."""
        return -math.inf if self.height_m is None else self.height_m


SMALLEST_RELATIVE_MASS = 1e-4
"""Lower end of the power-law mass distribution of shed fragments, relative to its upper end."""


def power_law_weights(n: int, mass_index: float, random: RandomSource) -> np.ndarray:
    """n weights from a truncated power law, N(>x) ~ x^-s on [1e-4, 1], normalised to sum to 1.

    Args:
        n (int): Number of weights.
        mass_index (float): s of the cumulative distribution.
        random (RandomSource): Source of uniform random numbers (n draws).

    Returns:
        np.ndarray: Weights, summing to 1.
    """
    low = SMALLEST_RELATIVE_MASS ** (-mass_index)
    weights = np.array([(low - random.uniform() * (low - 1.0)) ** (-1.0 / mass_index) for _ in range(n)])
    return weights / weights.sum()


def _draw(bounds: tuple[float, float], random: RandomSource) -> float:
    low, high = bounds
    return low + (high - low) * random.uniform()


def apply_event(
    parent: Fragment,
    event: FragmentationEvent,
    next_strength_pa: float,
    conditions: BreakupConditions,
    bulk_density: float,
    strength_scaling_exponent: float,
    random: RandomSource,
) -> tuple[Fragment | None, list[Fragment]]:
    """Fragment the main body at an observed event.

    Shed fragments get a lateral velocity from :func:`separation_kick`
    (radius ratio to the main body, or to the largest fragment after a
    terminal event; two draws per fragment) and a strength scaled from the event's
    dynamic pressure, S = S_event (m_main / m)^alpha. The dust keeps the
    parent velocity; the surviving main body closes the momentum balance and
    gets ``next_strength_pa``. After a terminal event the fragments keep their
    lateral kicks without a balancing main body (a small momentum excess).

    Args:
        parent (Fragment): Main body at the event (its strength is the event's pressure).
        event (FragmentationEvent): The event.
        next_strength_pa (float): Strength of the surviving main body [Pa].
        conditions (BreakupConditions): Flow conditions at the event.
        bulk_density (float): Meteoroid bulk density [kg/m^3].
        strength_scaling_exponent (float): alpha of the strength scaling.
        random (RandomSource): Source of uniform random numbers.

    Returns:
        tuple[Fragment | None, list[Fragment]]: Surviving main body (None after
        a terminal event) and the shed fragments. Ids are "<parent>[0]" for the
        main body and "<parent>[1]", "<parent>[2]", ... for the fragments, so
        they cannot collide with the "<parent>1", "<parent>2" of binary splits.
    """
    position = parent.state[:3]
    velocity = parent.state[3:6]
    mass = parent.state[6]

    dust = _draw(event.dust_fraction, random) * mass
    if event.terminal:
        shed_mass = mass - dust
    else:
        shed_mass = min(_draw(event.fragment_fraction, random) * mass, mass - dust)
    main_mass = 0.0 if event.terminal else mass - dust - shed_mass
    masses = shed_mass * power_law_weights(event.n_fragments, event.mass_index, random)
    reference_mass = main_mass if main_mass > 0.0 else float(masses.max())

    fragments = []
    momentum_shed = np.zeros(3)
    for index, fragment_mass in enumerate(masses, start=1):
        radius_ratio = min(1.0, (fragment_mass / reference_mass) ** (1.0 / 3.0))
        fragment_velocity = velocity + separation_kick(velocity, radius_ratio, conditions, bulk_density, random)
        momentum_shed += fragment_mass * fragment_velocity
        strength = parent.strength_pa * (mass / fragment_mass) ** strength_scaling_exponent
        state = np.concatenate([position, fragment_velocity, [fragment_mass]])
        fragments.append(Fragment(f"{parent.fragment_id}[{index}]", parent.time_s, state, strength))

    main = None
    if main_mass > 0.0:
        main_velocity = (mass * velocity - momentum_shed - dust * velocity) / main_mass
        state = np.concatenate([position, main_velocity, [main_mass]])
        main = Fragment(f"{parent.fragment_id}[0]", parent.time_s, state, next_strength_pa)
    return main, fragments
