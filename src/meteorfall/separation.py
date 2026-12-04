"""Lateral separation of fragments after a breakup (thesis Sec. 4.9.3).

Final lateral (separation) velocity of the smaller of two initially
touching, axially aligned spheres in hypersonic flow, from the
computations of Laurence, Parziale & Deiterding (2012, J. Fluid Mech. 713,
159-182) as digitised in thesis Fig. 20. The Mach 10 and 25 curves agree
with Laurence & Deiterding (2011, J. Fluid Mech. 676, Fig. 18).

The tables give the normalised velocity

    V_hat = sqrt(rho_m / rho_a) * V_T / V

against the radius ratio r2/r1 (first column), so that

    V_T = V_hat * sqrt(rho_a / rho_m) * V.

V_hat is the square root of the Passey & Melosh constant C in the
equal-size form V_T = sqrt(C rho_a / rho_m) V: for identical spheres
V_hat = 0.2, i.e. C = 0.04 (Laurence & Deiterding 2011, Sec. 4.2).

The tables describe two touching spheres and give no speed below a radius
ratio of 0.2-0.4, where the secondary is entrained in the primary's shock
layer. A fragment of a breaking meteoroid is not one of two spheres but
one of a cloud, which disperses sideways as a whole (Passey & Melosh 1980;
Artemieva & Shuvalov 1996, 2001). MeteorFall therefore gives every
fragment at least the equal-size Passey-Melosh speed, V_hat >= sqrt(C),
with C drawn per fragment from DISPERSION_CONSTANT_RANGE (issue #3; an
assumption, see docs/model.md).
"""

import math

import numpy as np

SEPARATION_TABLES: dict[float, np.ndarray] = {
    4.0: np.array(
        [
            [0.4, 0.3], [0.45, 0.38], [0.5, 0.5], [0.525, 0.6], [0.55, 0.8], [0.6, 0.8], [0.65, 0.65],
            [0.7, 0.55], [0.75, 0.45], [0.8, 0.38], [0.85, 0.33], [0.925, 0.28], [1.0, 0.24],
        ]
    ),
    6.0: np.array(
        [[0.4, 0.33], [0.45, 0.45], [0.5, 1.0], [0.55, 0.83], [0.6, 0.68], [0.65, 0.58], [0.7, 0.49], [0.85, 0.3], [1.0, 0.22]]
    ),
    10.0: np.array(
        [
            [0.2, 0.15], [0.4, 0.38], [0.45, 0.98], [0.5, 0.9], [0.525, 0.85], [0.55, 0.73], [0.6, 0.61],
            [0.7, 0.45], [0.85, 0.3], [1.0, 0.2],
        ]
    ),
    25.0: np.array(
        [
            [0.2, 0.15], [0.4, 0.4], [0.45, 1.06], [0.475, 0.93], [0.5, 0.87], [0.55, 0.7], [0.6, 0.6],
            [0.7, 0.45], [0.85, 0.3], [1.0, 0.2],
        ]
    ),
}

_MACH_NODES = np.array(sorted(SEPARATION_TABLES))

DISPERSION_CONSTANT_RANGE: tuple[float, float] = (0.02, 0.1)
"""Range of the Passey-Melosh constant C of the dispersion floor (thesis Sec. 4.9; Artemieva & Shuvalov).
C is drawn uniformly in this range for each fragment."""


def _table_value(mach: float, radius_ratio: float) -> float:
    """Linear interpolation in one table: 0 below its smallest ratio (entrained),
    the equal-size value above its largest."""
    table = SEPARATION_TABLES[mach]
    return float(np.interp(radius_ratio, table[:, 0], table[:, 1], left=0.0))


def normalised_separation_velocity(radius_ratio: float, mach: float) -> float:
    """Normalised separation velocity V_hat at a radius ratio and Mach number.

    Interpolates each table in the radius ratio and then linearly in Mach
    between the tables; outside Mach 4-25 the nearest table is used. Below
    the smallest tabulated ratio of a table the secondary is assumed to stay
    entrained in the primary's shock layer, so that table contributes 0
    (thesis Sec. 4.9.3).

    Args:
        radius_ratio (float): Radius of the secondary over that of the primary.
        mach (float): Mach number of the parent fragment.

    Returns:
        float: V_hat.
    """
    values = [_table_value(float(node), radius_ratio) for node in _MACH_NODES]
    return float(np.interp(mach, _MACH_NODES, values))


def dispersion_constant(uniform: float) -> float:
    """Passey-Melosh constant C for a uniform number in [0, 1), uniform in DISPERSION_CONSTANT_RANGE."""
    low, high = DISPERSION_CONSTANT_RANGE
    return low + (high - low) * uniform


def separation_velocity_with_floor(radius_ratio: float, mach: float, dispersion_c: float) -> float:
    """Normalised separation velocity with the cloud-dispersion floor (issue #3).

    The larger of the two-sphere value of Laurence, Parziale & Deiterding
    (:func:`normalised_separation_velocity`) and the equal-size
    Passey-Melosh value sqrt(C): V_T = max(V_hat_LD, sqrt(C)) sqrt(rho_a / rho_m) V.

    Args:
        radius_ratio (float): Radius of the secondary over that of the primary.
        mach (float): Mach number of the parent fragment (air-relative).
        dispersion_c (float): Passey-Melosh constant C of this fragment.

    Returns:
        float: V_hat.
    """
    return max(normalised_separation_velocity(radius_ratio, mach), math.sqrt(dispersion_c))
