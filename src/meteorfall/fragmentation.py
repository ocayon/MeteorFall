"""Discrete fragmentation event (thesis Sec. 4.9).

At a breakup the parent splits into two fragments and a dust cloud:

* masses: the primary takes U(0.5, 1) of the parent mass, the secondary
  U(0, 1) of the rest, and the dust (not integrated further) the remainder;
* strengths: S_child = S_parent (m_parent / m_child)^alpha (Weibull scaling);
* velocities: the secondary gets a lateral velocity perpendicular to the
  parent velocity, V_T = V_hat(r2/r1, Ma) sqrt(rho_a / rho_m) V, with V_hat
  from Laurence, Parziale & Deiterding (2012) (see :mod:`.separation`), and
  the primary's velocity follows from conservation of momentum, with the
  dust keeping the parent velocity.
"""

from dataclasses import dataclass
import math

import numpy as np

from .constants import GAMMA_AIR, R_AIR
from .randomness import RandomSource
from .separation import normalised_separation_velocity


@dataclass(frozen=True)
class Fragment:
    """A fragment at the start of its integration.

    Attributes:
        fragment_id (str): Lineage id: "1" is the initial body, "12" the second
            child of "1", and so on.
        time_s (float): Time since the first trajectory point [s].
        state (np.ndarray): [x, y, z, vx, vy, vz, m] in ECEF [m, m/s, kg].
        strength_pa (float): Aerodynamic strength (breakup dynamic pressure) [Pa].
    """

    fragment_id: str
    time_s: float
    state: np.ndarray
    strength_pa: float


@dataclass(frozen=True)
class BreakupConditions:
    """Flow conditions at the breakup point.

    Attributes:
        air_density (float): Air density [kg/m^3].
        air_temperature (float): Air temperature [K].
    """

    air_density: float
    air_temperature: float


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


def split_in_two(
    parent: Fragment,
    conditions: BreakupConditions,
    bulk_density: float,
    strength_scaling_exponent: float,
    random: RandomSource,
) -> list[Fragment]:
    """Split a fragment into a primary, a secondary and dust.

    Random draws, in order: primary mass fraction, secondary mass fraction,
    and the azimuth of the lateral velocity.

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
    speed = float(np.linalg.norm(velocity))

    mass_primary = 0.5 * mass * random.uniform() + 0.5 * mass
    mass_secondary = (mass - mass_primary) * random.uniform()
    mass_dust = mass - mass_primary - mass_secondary

    radius_ratio = (mass_secondary / mass_primary) ** (1.0 / 3.0)
    mach = speed / math.sqrt(GAMMA_AIR * R_AIR * conditions.air_temperature)
    normalised_speed = normalised_separation_velocity(radius_ratio, mach)

    direction = lateral_direction(velocity, random)
    lateral_speed = normalised_speed * math.sqrt(conditions.air_density / bulk_density) * speed
    velocity_secondary = velocity + lateral_speed * direction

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
