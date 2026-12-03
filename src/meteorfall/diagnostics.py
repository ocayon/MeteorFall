"""Diagnostics of a simulated fall, for calibration against fireball observations.

* :func:`breakup_table`: height, dynamic pressure, dust and speed at every
  breakup, to compare with the flares of a light curve.
* :func:`luminous_end`: where the fragments slow below the speed at which
  a fireball stops glowing, to compare with the observed end of the luminous
  trajectory.
"""

from dataclasses import dataclass, replace
import re

import numpy as np
from scipy.integrate import solve_ivp

from .atmosphere import AtmosphereTable
from .dynamics import FragmentDynamics
from .geodesy import geodetic_height
from .simulation import FallResult, FragmentRecord, Outcome

MAIN_BODY_ID = re.compile(r"1(\[0\])*")
"""Ids of the initial body and of its surviving main body after each event."""

LUMINOUS_SPEED_M_S = 3000.0
"""Speed below which a fireball fragment stops glowing (end of ablation) [m/s]."""


def is_main_body(record: FragmentRecord) -> bool:
    """True for the initial body and the main body that survives each fragmentation event."""
    return MAIN_BODY_ID.fullmatch(record.fragment_id) is not None


@dataclass(frozen=True)
class Breakup:
    """One breakup of a simulated fall.

    Attributes:
        fragment_id (str): Id of the fragment that broke up.
        height_m (float): Height [m].
        dynamic_pressure_pa (float): Dynamic pressure, ground-relative speed [Pa].
        speed_m_s (float): Speed [m/s].
        mass_kg (float): Mass before the breakup [kg].
        dust_kg (float): Mass released as dust [kg].
        main_body (bool): The breakup is a fragmentation event of the main body.
    """

    fragment_id: str
    height_m: float
    dynamic_pressure_pa: float
    speed_m_s: float
    mass_kg: float
    dust_kg: float
    main_body: bool


def breakup_table(result: FallResult, atmosphere: AtmosphereTable) -> list[Breakup]:
    """All breakups of a fall, in the order they were integrated.

    Children start where and when their parent broke up, so the dust of a
    breakup is the parent's mass minus the masses born at that time.

    Args:
        result (FallResult): Simulated fall.
        atmosphere (AtmosphereTable): Atmosphere used for the fall.

    Returns:
        list[Breakup]: One entry per breakup.
    """
    born_mass: dict[float, float] = {}
    for record in result.records[1:]:
        born_mass[record.start_time_s] = born_mass.get(record.start_time_s, 0.0) + record.start_state[6]
    table = []
    for record in result.records:
        if record.outcome is not Outcome.BREAKUP:
            continue
        height = geodetic_height(*record.end_state[:3])
        speed = float(np.linalg.norm(record.end_state[3:6]))
        mass = float(record.end_state[6])
        table.append(
            Breakup(
                fragment_id=record.fragment_id,
                height_m=height,
                dynamic_pressure_pa=atmosphere.density(height) * speed * speed,
                speed_m_s=speed,
                mass_kg=mass,
                dust_kg=mass - born_mass.get(record.end_time_s, 0.0),
                main_body=is_main_body(record),
            )
        )
    return table


@dataclass(frozen=True)
class LuminousEnd:
    """Where the fragments of a fall stop glowing.

    Attributes:
        height_m (float): Lowest height at which a fragment heavier than the
            mass limit still moves faster than the luminous speed [m] (NaN if none).
        fragment_heights_m (dict[str, float]): Height at which each such
            fragment slows below the luminous speed [m], by fragment id.
    """

    height_m: float
    fragment_heights_m: dict[str, float]


def luminous_end(
    result: FallResult,
    dynamics: FragmentDynamics,
    speed_m_s: float = LUMINOUS_SPEED_M_S,
    min_mass_kg: float = 0.005,
) -> LuminousEnd:
    """Lowest height at which the fall still glows, from the fragments on the ground.

    Each fragment that reaches the ground heavier than ``min_mass_kg`` is
    integrated again from its start (with its own drag factor) until its
    speed drops below ``speed_m_s``.

    Args:
        result (FallResult): Simulated fall.
        dynamics (FragmentDynamics): Dynamics of the fall (properties, atmosphere, wind).
        speed_m_s (float): Speed below which a fragment no longer glows [m/s].
        min_mass_kg (float): Lightest ground fragment considered [kg].

    Returns:
        LuminousEnd: Lowest luminous height and the height of each fragment.
    """

    def slowed(t, y):
        return np.linalg.norm(y[3:6]) - speed_m_s

    slowed.terminal = True
    slowed.direction = -1

    heights = {}
    for record in result.ground_records:
        if record.end_state[6] < min_mass_kg:
            continue
        if np.linalg.norm(record.start_state[3:6]) < speed_m_s:
            heights[record.fragment_id] = geodetic_height(*record.start_state[:3])
            continue
        fragment_dynamics = dynamics
        if record.drag_factor != 1.0:
            shaped = replace(
                dynamics.properties,
                shape_density_coefficient=dynamics.properties.shape_density_coefficient * record.drag_factor,
            )
            fragment_dynamics = FragmentDynamics(
                shaped, dynamics.atmosphere, dynamics.wind, dynamics.ground_height_m, dynamics.settings
            )
        solution = solve_ivp(
            fragment_dynamics.rhs,
            (record.start_time_s, record.end_time_s),
            record.start_state,
            rtol=dynamics.settings.relative_tolerance,
            atol=dynamics.settings.absolute_tolerance,
            events=slowed,
        )
        if len(solution.t_events[0]):
            heights[record.fragment_id] = geodetic_height(*solution.y_events[0][0][:3])
    lowest = min(heights.values()) if heights else float("nan")
    return LuminousEnd(height_m=lowest, fragment_heights_m=heights)
