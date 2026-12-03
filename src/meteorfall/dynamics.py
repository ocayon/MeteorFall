"""Equations of motion of one fragment in the Earth-fixed frame (thesis Eqs. 40-49).

State y = [x, y, z, vx, vy, vz, m] in ECEF:

    dr/dt = v
    dv/dt = -K rho_a m^(-1/3) |v| v_r - GM r / |r|^3 - 2 Omega x v - Omega x (Omega x r)
    dm/dt = -K sigma rho_a m^(2/3) |v|^3

with v_r = v - w the velocity relative to the wind w. The right-hand side is
written with plain floats because it dominates the run time.
"""

from dataclasses import dataclass
import math

from .atmosphere import AtmosphereTable
from .cases import MeteoroidProperties
from .constants import GM_EARTH_LEGACY, OMEGA_EARTH_LEGACY
from .geodesy import geodetic_height
from .wind import WindProfile


@dataclass(frozen=True)
class IntegrationSettings:
    """Numerical settings of the fragment integration.

    Attributes:
        relative_tolerance (float): ``rtol`` of the Runge-Kutta solver.
        absolute_tolerance (float): ``atol`` of the Runge-Kutta solver.
        max_flight_time_s (float): Integration window of each fragment [s].
        min_fragment_mass_kg (float): Fragments lighter than this are dropped [kg].
    """

    relative_tolerance: float = 1e-8
    absolute_tolerance: float = 1e-8
    max_flight_time_s: float = 1000.0
    min_fragment_mass_kg: float = 1e-3


class FragmentDynamics:
    """Right-hand side and stopping events for one fragment.

    Args:
        properties (MeteoroidProperties): Meteoroid properties (K and sigma are used).
        atmosphere (AtmosphereTable): Air density and temperature profile.
        wind (WindProfile): Wind profile (use ``WindProfile.calm()`` for no wind).
        ground_height_m (float): Height of the ground [m].
        settings (IntegrationSettings): Numerical settings.
    """

    def __init__(
        self,
        properties: MeteoroidProperties,
        atmosphere: AtmosphereTable,
        wind: WindProfile,
        ground_height_m: float,
        settings: IntegrationSettings = IntegrationSettings(),
    ) -> None:
        self.properties = properties
        self.atmosphere = atmosphere
        self.wind = wind
        self.ground_height_m = ground_height_m
        self.settings = settings
        self.gm = GM_EARTH_LEGACY
        self.omega = OMEGA_EARTH_LEGACY

    def rhs(self, t: float, y) -> list[float]:
        """Time derivative of the state (thesis ``odefcn.m``)."""
        x, yy, z, vx, vy, vz, m = y
        r = math.sqrt(x * x + yy * yy + z * z)
        speed = math.sqrt(vx * vx + vy * vy + vz * vz)
        height = geodetic_height(x, yy, z)
        rho = self.atmosphere.density(height)
        wx, wy, wz = self.wind.velocity_at(height)

        # As in the thesis code: the wind is subtracted from the velocity
        # before the derivative is assembled, so the position also advances
        # with the air-relative velocity (review finding R1).
        vx, vy, vz = vx - wx, vy - wy, vz - wz

        k = self.properties.shape_density_coefficient
        cube_root_mass = math.copysign(abs(m) ** (1.0 / 3.0), m)
        drag = rho * k * speed / cube_root_mass
        gravity = self.gm / (r * r * r)
        omega = self.omega
        return [
            vx,
            vy,
            vz,
            -drag * vx - gravity * x + 2.0 * omega * vy + omega * omega * x,
            -drag * vy - gravity * yy - 2.0 * omega * vx + omega * omega * yy,
            -drag * vz - gravity * z,
            -k * self.properties.ablation_coefficient * abs(m) ** (2.0 / 3.0) * rho * speed**3,
        ]

    def dynamic_pressure(self, y) -> float:
        """Stagnation pressure rho_a |v|^2 [Pa] used as breakup criterion."""
        height = geodetic_height(y[0], y[1], y[2])
        return self.atmosphere.density(height) * (y[3] * y[3] + y[4] * y[4] + y[5] * y[5])

    def events(self, strength_pa: float) -> list:
        """Terminal events: ground reached, mass below threshold, breakup."""

        def ground(t, y):
            return geodetic_height(y[0], y[1], y[2]) - self.ground_height_m

        def ablated(t, y):
            return y[6] - self.settings.min_fragment_mass_kg

        def breakup(t, y):
            return strength_pa - self.dynamic_pressure(y)

        for event in (ground, ablated, breakup):
            event.terminal = True
        return [ground, ablated, breakup]
