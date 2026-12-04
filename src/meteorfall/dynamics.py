"""Equations of motion of one fragment in the Earth-fixed frame (thesis Eqs. 40-49).

State y = [x, y, z, vx, vy, vz, m] in ECEF:

    dr/dt = v
    dv/dt = -K rho_a m^(-1/3) |v_r| v_r - GM r / |r|^3 - 2 Omega x v - Omega x (Omega x r)
    dm/dt = -K sigma rho_a m^(2/3) |v_r|^3

(with sigma + eta for an eroding fragment, eta its erosion coefficient: :mod:`.fragmentation`)

with v the velocity relative to the ground and v_r = v - w the velocity
relative to the air (wind w). Drag, ablation and the breakup criterion
depend on v_r; the position and the Coriolis term on v. The right-hand side
is written with plain floats because it dominates the run time.
"""

from bisect import bisect_right
from dataclasses import dataclass, replace
import math
from typing import TYPE_CHECKING

from .atmosphere import AtmosphereTable
from .cases import MeteoroidProperties
from .constants import GAMMA_AIR, GM_EARTH, OMEGA_EARTH, R_AIR
from .geodesy import ecef_to_lla, geodetic_height
from .wind import WindProfile

if TYPE_CHECKING:
    from .terrain import TerrainGrid


DRAG_MACH = (0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0, 4.0)
DRAG_GAMMA = (0.328, 0.351, 0.389, 0.441, 0.504, 0.552, 0.596, 0.632, 0.618, 0.580)
"""Drag coefficient Gamma of a symmetric body against Mach number (Ceplecha 1987, Sec. 13)."""

SPHERE_SHAPE_FACTOR = 1.209
"""Shape factor A = S / V^(2/3) of a sphere, (9 pi / 16)^(1/3)."""


def sphere_shape_density_coefficient(density_kg_m3: float) -> float:
    """K = Gamma(4) A rho^(-2/3) of a sphere: Ceplecha's Gamma(4) = 0.58 times A = 1.209 [m^2 kg^(-2/3)].

    The reference of the fragment drag range ``fragment_drag_factor_sphere`` (issue #43).
    """
    return DRAG_GAMMA[-1] * SPHERE_SHAPE_FACTOR * density_kg_m3 ** (-2.0 / 3.0)


def drag_factor(mach: float) -> float:
    """Drag relative to its hypersonic value, Gamma(M) / Gamma(4) (Ceplecha 1987).

    The shape-density coefficient K is fitted to the luminous flight, where
    the Mach number is far above 4; below Mach 4 the drag follows Ceplecha's
    table, down to 0.57 of the hypersonic value at Mach 0.2 (dark flight).

    Args:
        mach (float): Mach number of the air-relative speed.

    Returns:
        float: Factor on K (1 above Mach 4).
    """
    if mach >= DRAG_MACH[-1]:
        return 1.0
    if mach <= DRAG_MACH[0]:
        return DRAG_GAMMA[0] / DRAG_GAMMA[-1]
    i = bisect_right(DRAG_MACH, mach) - 1
    w = (mach - DRAG_MACH[i]) / (DRAG_MACH[i + 1] - DRAG_MACH[i])
    return (DRAG_GAMMA[i] + w * (DRAG_GAMMA[i + 1] - DRAG_GAMMA[i])) / DRAG_GAMMA[-1]


@dataclass(frozen=True)
class IntegrationSettings:
    """Numerical settings of the fragment integration.

    Attributes:
        relative_tolerance (float): ``rtol`` of the Runge-Kutta solver.
        absolute_tolerance (float): ``atol`` of the Runge-Kutta solver.
        max_flight_time_s (float): Integration window of each fragment [s]. A
            gram-sized fragment released at 35 km needs about 20 min to land.
        min_fragment_mass_kg (float): Fragments lighter than this, at birth or
            through ablation, are no longer followed [kg].
        solver (str): ``"numba"`` for the compiled integrator
            (:mod:`meteorfall.integrator`), ``"scipy"`` for ``solve_ivp`` with
            :class:`FragmentDynamics`. Both run the same RK45 algorithm.
        luminous_speed_m_s (float): Speed below which a fragment stops glowing
            [m/s]; each fragment records where it drops below it.
        record_tracks (bool): Keep the dense output of each fragment while it
            is faster than the luminous speed (needed for the light curve).
    """

    relative_tolerance: float = 1e-8
    absolute_tolerance: float = 1e-8
    max_flight_time_s: float = 3600.0
    min_fragment_mass_kg: float = 1e-3
    solver: str = "numba"
    luminous_speed_m_s: float = 3000.0
    record_tracks: bool = False

    def __post_init__(self) -> None:
        if self.solver not in ("numba", "scipy"):
            raise ValueError(f"unknown solver {self.solver!r}; use 'numba' or 'scipy'")


class FragmentDynamics:
    """Right-hand side and stopping events for one fragment.

    Args:
        properties (MeteoroidProperties): Meteoroid properties (K and sigma are used).
        atmosphere (AtmosphereTable): Air density and temperature profile.
        wind (WindProfile): Wind profile (use ``WindProfile.calm()`` for no wind).
        ground_height_m (float): Height of the ground [m], used where there is no terrain.
        settings (IntegrationSettings): Numerical settings.
        terrain (TerrainGrid | None): Ground heights under the fall; None for a
            flat ground at ``ground_height_m``.
    """

    def __init__(
        self,
        properties: MeteoroidProperties,
        atmosphere: AtmosphereTable,
        wind: WindProfile,
        ground_height_m: float,
        settings: IntegrationSettings = IntegrationSettings(),
        terrain: "TerrainGrid | None" = None,
    ) -> None:
        self.properties = properties
        self.atmosphere = atmosphere
        self.wind = wind
        self.ground_height_m = ground_height_m
        self.settings = settings
        self.terrain = terrain
        self.gm = GM_EARTH
        self.omega = OMEGA_EARTH

    def rhs(self, t: float, y) -> list[float]:
        """Time derivative of the state y = [x, y, z, vx, vy, vz, m]."""
        x, yy, z, vx, vy, vz, m = y
        r = math.sqrt(x * x + yy * yy + z * z)
        height = geodetic_height(x, yy, z)
        rho = self.atmosphere.density(height)
        wx, wy, wz = self.wind.velocity_at(height)
        ux, uy, uz = vx - wx, vy - wy, vz - wz  # velocity relative to the air
        air_speed = math.sqrt(ux * ux + uy * uy + uz * uz)

        k = self.properties.shape_density_coefficient
        cube_root_mass = math.copysign(abs(m) ** (1.0 / 3.0), m)
        mach = air_speed / math.sqrt(GAMMA_AIR * R_AIR * self.atmosphere.temperature_at(height))
        drag = rho * k * drag_factor(mach) * air_speed / cube_root_mass
        gravity = self.gm / (r * r * r)
        omega = self.omega
        return [
            vx,
            vy,
            vz,
            -drag * ux - gravity * x + 2.0 * omega * vy + omega * omega * x,
            -drag * uy - gravity * yy - 2.0 * omega * vx + omega * omega * yy,
            -drag * uz - gravity * z,
            -k * self.properties.ablation_coefficient * abs(m) ** (2.0 / 3.0) * rho * air_speed**3,
        ]

    def drag_acceleration(self, y) -> list[float]:
        """Acceleration by the air alone [m/s^2] (the drag term of :meth:`rhs`): its work is what the meteor
        radiates, not gravity's (issue #10)."""
        x, yy, z, vx, vy, vz, m = y
        height = geodetic_height(x, yy, z)
        rho = self.atmosphere.density(height)
        wx, wy, wz = self.wind.velocity_at(height)
        ux, uy, uz = vx - wx, vy - wy, vz - wz
        air_speed = math.sqrt(ux * ux + uy * uy + uz * uz)
        cube_root_mass = math.copysign(abs(m) ** (1.0 / 3.0), m)
        mach = air_speed / math.sqrt(GAMMA_AIR * R_AIR * self.atmosphere.temperature_at(height))
        drag = rho * self.properties.shape_density_coefficient * drag_factor(mach) * air_speed / cube_root_mass
        return [-drag * ux, -drag * uy, -drag * uz]

    def dynamic_pressure(self, y) -> float:
        """Stagnation pressure rho_a |v_r|^2 [Pa] used as breakup criterion."""
        height = geodetic_height(y[0], y[1], y[2])
        wx, wy, wz = self.wind.velocity_at(height)
        ux, uy, uz = y[3] - wx, y[4] - wy, y[5] - wz
        return self.atmosphere.density(height) * (ux * ux + uy * uy + uz * uz)

    def with_drag_factor(self, factor: float) -> "FragmentDynamics":
        """The same dynamics for a fragment whose K is ``factor`` times the calibrated one (its shape)."""
        if factor == 1.0:
            return self
        shaped = replace(self.properties, shape_density_coefficient=self.properties.shape_density_coefficient * factor)
        return FragmentDynamics(shaped, self.atmosphere, self.wind, self.ground_height_m, self.settings, self.terrain)

    def with_mass_loss_coefficient(self, coefficient: float) -> "FragmentDynamics":
        """The same dynamics for a fragment that loses mass with sigma + eta = ``coefficient`` [s^2/m^2]
        (an eroding fragment, or one with its own sigma)."""
        if coefficient == self.properties.ablation_coefficient:
            return self
        changed = replace(self.properties, ablation_coefficient=coefficient)
        return FragmentDynamics(changed, self.atmosphere, self.wind, self.ground_height_m, self.settings, self.terrain)

    def events(self, strength_pa: float, trigger_height_m: float = -math.inf) -> list:
        """Terminal events: ground reached, mass below threshold, breakup.

        Args:
            strength_pa (float): Breakup dynamic pressure [Pa].
            trigger_height_m (float): Height at which the fragment breaks up
                whatever its dynamic pressure [m]; -inf for none.

        Returns:
            list: Event functions for ``solve_ivp``, in the order ground,
            ablated, breakup, and (if finite) the height trigger.
        """

        def ground(t, y):
            if self.terrain is not None:
                lat, lon, height = ecef_to_lla(y[0], y[1], y[2])
                return height - self.terrain.height_at(lat, lon)
            return geodetic_height(y[0], y[1], y[2]) - self.ground_height_m

        def ablated(t, y):
            return y[6] - self.settings.min_fragment_mass_kg

        def breakup(t, y):
            return strength_pa - self.dynamic_pressure(y)

        breakup.direction = -1  # only as the pressure rises through the strength (#11)
        events = [ground, ablated, breakup]
        if math.isfinite(trigger_height_m):

            def height_trigger(t, y):
                return geodetic_height(y[0], y[1], y[2]) - trigger_height_m

            height_trigger.direction = -1
            events.append(height_trigger)
        for event in events:
            event.terminal = True
        return events

    def luminous_event(self):
        """Non-terminal event: the ground-relative speed drops below the luminous speed."""

        def slowed(t, y):
            return math.sqrt(y[3] * y[3] + y[4] * y[4] + y[5] * y[5]) - self.settings.luminous_speed_m_s

        slowed.terminal = False
        slowed.direction = -1.0
        return slowed
