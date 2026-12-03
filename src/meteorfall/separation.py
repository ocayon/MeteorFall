"""Lateral separation of fragments after a breakup (thesis Sec. 4.9.3).

Normalised separation velocity of the smaller of two spheres in hypersonic
flow, digitised from Laurence & Deiterding (2011, J. Fluid Mech. 676,
Fig. 20) for four Mach numbers. The first column is the size ratio of the
fragments, the second the normalised separation velocity.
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


def _table_value(mach: float, ratio: float) -> float:
    """Linear interpolation in one table; NaN outside its ratio range (MATLAB ``interp1``)."""
    table = SEPARATION_TABLES[mach]
    return float(np.interp(ratio, table[:, 0], table[:, 1], left=np.nan, right=np.nan))


def separation_coefficient(ratio: float, mach: float) -> float:
    """Tabulated separation value at a size ratio and Mach number.

    Interpolates each table in the ratio and then linearly in Mach between
    the two bracketing tables; above Mach 25 the Mach 25 table is used.
    Returns 0 where the value is undefined: ratio outside the tabulated
    range, Mach at or below 4, or Mach exactly on a table node (the thesis
    code left the value undefined in the last two cases).

    Args:
        ratio (float): Size ratio of the secondary to the primary fragment.
        mach (float): Mach number of the parent fragment.

    Returns:
        float: The tabulated value, or 0.
    """
    if mach > 25.0:
        value = _table_value(25.0, ratio)
    else:
        value = np.nan
        for low, high in zip(_MACH_NODES[:-1], _MACH_NODES[1:]):
            if low < mach < high:
                at_high = _table_value(high, ratio)
                at_low = _table_value(low, ratio)
                value = at_low + (mach - low) / (high - low) * (at_high - at_low)
                break
    return 0.0 if np.isnan(value) else value
