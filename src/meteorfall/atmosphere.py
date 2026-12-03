"""Atmosphere models.

* :func:`us76_pressure`, :func:`us76_temperature`, :func:`us76_density` - US
  Standard Atmosphere 1976 below 86 km, used by the wind model to place the
  GFS pressure levels in altitude and to convert pressure velocity.
* :class:`AtmosphereTable` - air density and temperature tabulated in
  altitude from NRLMSISE-00 (``pymsis``), interpolated log-linearly. The
  thesis code called NRLMSISE-00 at every right-hand-side evaluation at the
  local latitude/longitude; over a ~70 km ground track the horizontal
  variation is below 1e-3 relative, so a single profile is used.
"""

from dataclasses import dataclass
from datetime import datetime
import math

import numpy as np

from .constants import G0

# US76 layers in geopotential altitude: base height [m], lapse rate [K/m]
_US76_LAYERS = (
    (0.0, -0.0065),
    (11000.0, 0.0),
    (20000.0, 0.0010),
    (32000.0, 0.0028),
    (47000.0, 0.0),
    (51000.0, -0.0028),
    (71000.0, -0.0020),
    (84852.0, 0.0),
)
_US76_R = 8.31432 / 0.0289644  # [J kg^-1 K^-1] (R* / M0 as in US76)
_US76_R0 = 6356766.0  # [m] effective Earth radius for geopotential altitude


def _us76_bases() -> list[tuple[float, float, float, float]]:
    """Return (h_base, lapse, T_base, p_base) for each US76 layer."""
    bases = []
    temperature, pressure = 288.15, 101325.0
    for i, (h_base, lapse) in enumerate(_US76_LAYERS):
        bases.append((h_base, lapse, temperature, pressure))
        if i + 1 < len(_US76_LAYERS):
            dh = _US76_LAYERS[i + 1][0] - h_base
            if lapse == 0.0:
                pressure *= math.exp(-G0 * dh / (_US76_R * temperature))
            else:
                t_next = temperature + lapse * dh
                pressure *= (t_next / temperature) ** (-G0 / (_US76_R * lapse))
                temperature = t_next
    return bases


_US76_BASES = _us76_bases()


def _us76_layer(height_m: float, geopotential: bool) -> tuple[float, float, float, float, float]:
    """Geopotential offset in the layer and the layer's (h_base, lapse, T_base, p_base)."""
    h = height_m if geopotential else _US76_R0 * height_m / (_US76_R0 + height_m)
    for h_base, lapse, temperature, pressure in reversed(_US76_BASES):
        if h >= h_base:
            break
    return h - h_base, lapse, temperature, pressure, h_base


def us76_temperature(height_m: float, geopotential: bool = False) -> float:
    """US Standard Atmosphere 1976 temperature below 86 km.

    Args:
        height_m (float): Altitude [m]; geometric unless ``geopotential``.
        geopotential (bool): Treat ``height_m`` as geopotential altitude.

    Returns:
        float: Temperature [K].
    """
    dh, lapse, temperature, _, _ = _us76_layer(height_m, geopotential)
    return temperature + lapse * dh


def us76_pressure(height_m: float, geopotential: bool = False) -> float:
    """US Standard Atmosphere 1976 static pressure below 86 km.

    Args:
        height_m (float): Altitude [m]; geometric unless ``geopotential``.
        geopotential (bool): Treat ``height_m`` as geopotential altitude, like
            MATLAB ``atmoscoesa``.

    Returns:
        float: Pressure [Pa].
    """
    dh, lapse, temperature, pressure, _ = _us76_layer(height_m, geopotential)
    if lapse == 0.0:
        return pressure * math.exp(-G0 * dh / (_US76_R * temperature))
    return pressure * ((temperature + lapse * dh) / temperature) ** (-G0 / (_US76_R * lapse))


def us76_density(height_m: float, geopotential: bool = False) -> float:
    """US Standard Atmosphere 1976 density below 86 km [kg/m^3]."""
    return us76_pressure(height_m, geopotential) / (_US76_R * us76_temperature(height_m, geopotential))


@dataclass
class AtmosphereTable:
    """Density and temperature on a uniform altitude grid.

    Attributes:
        h0 (float): First altitude of the grid [m].
        dh (float): Grid spacing [m].
        log_rho (np.ndarray): Natural log of air density [ln(kg/m^3)].
        temperature (np.ndarray): Temperature [K].
    """

    h0: float
    dh: float
    log_rho: np.ndarray
    temperature: np.ndarray

    def __post_init__(self) -> None:
        self._log_rho = [float(v) for v in self.log_rho]
        self._temperature = [float(v) for v in self.temperature]
        self._n = len(self._log_rho)

    @classmethod
    def nrlmsise00(
        cls,
        lat_deg: float,
        lon_deg: float,
        time_utc: datetime,
        h_max_m: float = 200e3,
        dh_m: float = 10.0,
        f107: float | None = None,
        f107a: float | None = None,
        ap: float | None = None,
    ) -> "AtmosphereTable":
        """Tabulate NRLMSISE-00 at one location and time.

        By default the observed solar and geomagnetic indices of the epoch
        are used (``pymsis`` downloads and caches the CelesTrak space-weather
        file on first use). Pass all three to override them; the thesis code
        ran with the MATLAB ``atmosnrlmsise00`` defaults ``f107 = f107a = 150``
        and ``ap = 4``.

        Args:
            lat_deg (float): Geodetic latitude [deg].
            lon_deg (float): Longitude [deg].
            time_utc (datetime): Epoch (UTC, naive).
            h_max_m (float): Top of the table [m].
            dh_m (float): Grid spacing [m].
            f107 (float | None): Daily F10.7 flux.
            f107a (float | None): 81-day average F10.7 flux.
            ap (float | None): Daily Ap index.

        Returns:
            AtmosphereTable: The tabulated profile.
        """
        import pymsis

        alts_km = np.arange(0.0, h_max_m + dh_m / 2, dh_m) / 1000.0
        kwargs = {}
        if f107 is not None:
            kwargs = dict(f107s=[f107], f107as=[f107a], aps=[[ap] * 7], geomagnetic_activity=1)
        out = pymsis.calculate(np.datetime64(time_utc), lon_deg, lat_deg, alts_km, version=0, **kwargs)
        out = out.reshape(-1, out.shape[-1])
        rho = out[:, pymsis.Variable.MASS_DENSITY]
        temperature = out[:, pymsis.Variable.TEMPERATURE]
        return cls(h0=0.0, dh=dh_m, log_rho=np.log(rho), temperature=temperature)

    def _index(self, h: float) -> tuple[int, float]:
        s = (h - self.h0) / self.dh
        if s <= 0.0:
            return 0, s
        i = int(s)
        if i >= self._n - 1:
            i = self._n - 2
        return i, s - i

    def density(self, h: float) -> float:
        """Air density [kg/m^3] at geodetic height h [m] (log-linear interpolation)."""
        i, w = self._index(h)
        lr = self._log_rho
        return math.exp(lr[i] + w * (lr[i + 1] - lr[i]))

    def temperature_at(self, h: float) -> float:
        """Air temperature [K] at geodetic height h [m] (linear interpolation)."""
        i, w = self._index(h)
        tt = self._temperature
        return tt[i] + w * (tt[i + 1] - tt[i])
