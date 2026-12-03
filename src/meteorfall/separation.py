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
"""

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

_MACH_NODES = (4.0, 6.0, 10.0, 25.0)


def _table_value(mach: float, radius_ratio: float) -> float:
    """Linear interpolation in one table; NaN outside its ratio range."""
    table = SEPARATION_TABLES[mach]
    return float(np.interp(radius_ratio, table[:, 0], table[:, 1], left=np.nan, right=np.nan))


def normalised_separation_velocity(radius_ratio: float, mach: float) -> float:
    """Normalised separation velocity V_hat at a radius ratio and Mach number.

    Interpolates each table in the radius ratio and then linearly in Mach
    between the two bracketing tables; above Mach 25 the Mach 25 table is
    used. Below the smallest tabulated ratio the secondary is assumed to stay
    entrained in the primary's shock layer and 0 is returned (thesis Sec.
    4.9.3). Also returns 0 for Mach at or below 4 or exactly on a table node,
    where the thesis code left the value undefined.

    Args:
        radius_ratio (float): Radius of the secondary over that of the primary.
        mach (float): Mach number of the parent fragment.

    Returns:
        float: V_hat, or 0.
    """
    if mach > 25.0:
        value = _table_value(25.0, radius_ratio)
    else:
        value = np.nan
        for low, high in zip(_MACH_NODES[:-1], _MACH_NODES[1:]):
            if low < mach < high:
                at_high = _table_value(high, radius_ratio)
                at_low = _table_value(low, radius_ratio)
                value = at_low + (mach - low) / (high - low) * (at_high - at_low)
                break
    return 0.0 if np.isnan(value) else value
