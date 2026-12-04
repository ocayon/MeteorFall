"""Wind model: GFS analyses on pressure levels reduced to one vertical profile.

Thesis Sec. 4.8. The profile is evaluated at a single site (the end of the
luminous trajectory), every 500 m from 0 to 30 km. Each geometric altitude
is mapped to pressure with the US Standard Atmosphere 1976, the GFS fields
are interpolated linearly in (longitude, latitude, pressure) and in time
between the two analyses that bracket the event, the GFS pressure velocity
omega [Pa/s] is converted to an upward speed w = -omega / (rho g), and the
ENU wind is rotated to ECEF. Above the top of the profile the wind is zero,
as in the thesis (``taper_m`` = 0); other profiles taper it to zero (issue #40).
"""

from dataclasses import dataclass
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .atmosphere import us76_density, us76_pressure
from .constants import G0
from .geodesy import enu_to_ecef_vector


@dataclass(frozen=True)
class GfsWindSubset:
    """GFS 0.5 deg analyses around a fall site at the two bracketing analysis times.

    Field arrays have shape (lat, lon, level), with latitude descending as in
    the GFS files used by the thesis.

    Attributes:
        lon_deg (np.ndarray): Longitudes [deg, 0-360].
        lat_deg (np.ndarray): Latitudes [deg, descending].
        pressure_pa (np.ndarray): Pressure levels of the horizontal wind [Pa].
        pressure_vertical_pa (np.ndarray): Pressure levels of the vertical component [Pa].
        east (tuple[np.ndarray, np.ndarray]): Eastward wind at the two times [m/s].
        north (tuple[np.ndarray, np.ndarray]): Northward wind at the two times [m/s].
        vertical (tuple[np.ndarray, np.ndarray]): GFS vertical component at the two
            times (pressure velocity, Pa/s).
        time_first_s (float): First analysis time [s of day].
        time_second_s (float): Second analysis time [s of day].
        time_event_s (float): Event time [s of day].
    """

    lon_deg: np.ndarray
    lat_deg: np.ndarray
    pressure_pa: np.ndarray
    pressure_vertical_pa: np.ndarray
    east: tuple[np.ndarray, np.ndarray]
    north: tuple[np.ndarray, np.ndarray]
    vertical: tuple[np.ndarray, np.ndarray]
    time_first_s: float
    time_second_s: float
    time_event_s: float

    @classmethod
    def load(cls, path: Path) -> "GfsWindSubset":
        """Load a subset saved with :meth:`save`."""
        with np.load(path) as data:
            return cls(
                lon_deg=data["lon_deg"],
                lat_deg=data["lat_deg"],
                pressure_pa=data["pressure_pa"],
                pressure_vertical_pa=data["pressure_vertical_pa"],
                east=(data["east_first"], data["east_second"]),
                north=(data["north_first"], data["north_second"]),
                vertical=(data["vertical_first"], data["vertical_second"]),
                time_first_s=float(data["time_first_s"]),
                time_second_s=float(data["time_second_s"]),
                time_event_s=float(data["time_event_s"]),
            )

    def save(self, path: Path) -> None:
        """Save the subset as a compressed ``.npz`` file."""
        np.savez_compressed(
            path,
            lon_deg=self.lon_deg,
            lat_deg=self.lat_deg,
            pressure_pa=self.pressure_pa,
            pressure_vertical_pa=self.pressure_vertical_pa,
            east_first=self.east[0],
            east_second=self.east[1],
            north_first=self.north[0],
            north_second=self.north[1],
            vertical_first=self.vertical[0],
            vertical_second=self.vertical[1],
            time_first_s=self.time_first_s,
            time_second_s=self.time_second_s,
            time_event_s=self.time_event_s,
        )

    def _interpolate(self, field: np.ndarray, levels: np.ndarray, lat: float, lon: float, p: float) -> float:
        """Trilinear interpolation in (lat, lon, pressure); NaN outside the grid."""
        interpolator = RegularGridInterpolator(
            (self.lat_deg[::-1], self.lon_deg, levels),
            field[::-1, :, :],
            bounds_error=False,
            fill_value=np.nan,
        )
        return float(interpolator((lat, lon, p)))

    def _interpolate_in_time(self, first: float, second: float) -> float:
        weight = (self.time_event_s - self.time_first_s) / (self.time_second_s - self.time_first_s)
        return first + weight * (second - first)

    def wind_enu(self, lat_deg: float, lon_deg: float, pressure_pa: float) -> tuple[float, float, float]:
        """Eastward and northward wind [m/s] and pressure velocity [Pa/s] at the event time.

        Values outside the grids are NaN, as with MATLAB ``interp3``.
        """
        lon360 = lon_deg % 360.0
        components = []
        for pair, levels in (
            (self.east, self.pressure_pa),
            (self.north, self.pressure_pa),
            (self.vertical, self.pressure_vertical_pa),
        ):
            values = [self._interpolate(field, levels, lat_deg, lon360, pressure_pa) for field in pair]
            components.append(self._interpolate_in_time(*values))
        return tuple(components)


DEFAULT_TAPER_M = 5000.0
"""Height over which the wind falls linearly to zero above the top of a profile [m] (an assumption, issue #40)."""


@dataclass(frozen=True)
class WindProfile:
    """Wind velocity in ECEF axes on a uniform altitude grid.

    Above the top of the grid the wind does not stop in one step: it falls
    linearly from its top value to zero over ``taper_m`` and is zero above
    that (issue #40). Below the first altitude it is zero.

    Attributes:
        altitude_m (np.ndarray): Uniform altitude grid [m], ascending.
        velocity_ecef (np.ndarray): Wind velocity, shape (n, 3) [m/s].
        taper_m (float): Height above the top over which the wind falls to zero [m];
            0 sets it to zero at the top (the thesis GFS profile).
    """

    altitude_m: np.ndarray
    velocity_ecef: np.ndarray
    taper_m: float = DEFAULT_TAPER_M

    def __post_init__(self) -> None:
        if self.taper_m < 0.0:
            raise ValueError(f"taper_m must not be negative, got {self.taper_m}")
        object.__setattr__(self, "_z0", float(self.altitude_m[0]))
        object.__setattr__(self, "_dz", float(self.altitude_m[1] - self.altitude_m[0]))
        object.__setattr__(self, "_top", float(self.altitude_m[-1]))
        object.__setattr__(self, "_columns", [list(map(float, c)) for c in self.velocity_ecef.T])

    @classmethod
    def calm(cls) -> "WindProfile":
        """A profile with zero wind everywhere."""
        return cls(altitude_m=np.array([0.0, 1.0]), velocity_ecef=np.zeros((2, 3)))

    @classmethod
    def uniform(
        cls,
        east_m_s: float,
        north_m_s: float,
        lat_deg: float,
        lon_deg: float,
        top_m: float = 30000.0,
        taper_m: float = DEFAULT_TAPER_M,
    ) -> "WindProfile":
        """A horizontal wind, constant from the ground up to ``top_m``.

        Args:
            east_m_s (float): Eastward wind [m/s].
            north_m_s (float): Northward wind [m/s].
            lat_deg (float): Latitude where the local axes are defined [deg].
            lon_deg (float): Longitude where the local axes are defined [deg].
            top_m (float): Height above which the wind falls to zero [m].
            taper_m (float): Height over which it falls to zero [m].

        Returns:
            WindProfile: Uniform wind in ECEF axes.
        """
        velocity = enu_to_ecef_vector(east_m_s, north_m_s, 0.0, lat_deg, lon_deg)
        return cls(altitude_m=np.array([0.0, top_m]), velocity_ecef=np.vstack([velocity, velocity]), taper_m=taper_m)

    def raised(self, dz_m: float) -> "WindProfile":
        """The same winds with their heights raised by ``dz_m``.

        Weather models give heights above mean sea level; the model works above the WGS84 ellipsoid, so a profile
        is raised by the geoid height N of the site (issue #16). One level is added below, with the lowest wind, so
        that the profile still reaches ground that lies below its old first level after the shift.
        """
        altitude = np.concatenate([[self.altitude_m[0] - self._dz], self.altitude_m]) + dz_m
        velocity = np.vstack([self.velocity_ecef[:1], self.velocity_ecef])
        return WindProfile(altitude_m=altitude, velocity_ecef=velocity, taper_m=self.taper_m)

    def velocity_at(self, height_m: float) -> tuple[float, float, float]:
        """Wind velocity [m/s] in ECEF axes at geodetic height ``height_m``.

        Zero below the first grid altitude. Above the last one the top wind falls
        linearly to zero over ``taper_m``, and is zero above that.
        """
        vx, vy, vz = self._columns
        if height_m < self._z0:
            return 0.0, 0.0, 0.0
        if height_m >= self._top:
            above = height_m - self._top
            if above >= self.taper_m:
                return 0.0, 0.0, 0.0
            scale = 1.0 - above / self.taper_m
            return vx[-1] * scale, vy[-1] * scale, vz[-1] * scale
        position = (height_m - self._z0) / self._dz
        i = int(position)
        w = position - i
        return (
            vx[i] + w * (vx[i + 1] - vx[i]),
            vy[i] + w * (vy[i + 1] - vy[i]),
            vz[i] + w * (vz[i + 1] - vz[i]),
        )


_KNOT_M_S = 0.514444
_EARTH_RADIUS_M = 6371229.0  # as meteorfall.era5 (ECMWF mean radius)


def profile_from_sounding(
    path: Path,
    lat_deg: float,
    lon_deg: float,
    altitude_m: np.ndarray = np.arange(0.0, 30000.0 + 1.0, 500.0),
) -> WindProfile:
    """Wind profile from a radiosonde-style text table (University of Wyoming format).

    The table has the columns ``PRES HGHT TEMP DWPT RELH MIXR DRCT SKNT ...``:
    geopotential height [m], the direction the wind blows from [deg] and the
    speed. The speed is in knots (``SKNT``, the classic format) or in m/s when
    the header names the column ``SPED`` (the archive's current format).
    Heights are converted to geometric height,
    h = R Z / (R - Z). Below the lowest level the lowest wind is kept; above
    the highest the wind is zero. There is no vertical wind.

    Args:
        path (Path): Text file with the table.
        lat_deg (float): Latitude of the site, for the rotation to ECEF [deg].
        lon_deg (float): Longitude of the site [deg].
        altitude_m (np.ndarray): Uniform altitude grid of the profile [m].

    Returns:
        WindProfile: The profile.
    """
    levels = []
    speed_unit_m_s = _KNOT_M_S
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        fields = line.split()
        if "DRCT" in fields and fields.index("DRCT") + 1 < len(fields):
            speed_column = fields[fields.index("DRCT") + 1]
            if speed_column not in ("SKNT", "SPED"):
                raise ValueError(f"unknown wind speed column {speed_column!r} in {path}")
            speed_unit_m_s = _KNOT_M_S if speed_column == "SKNT" else 1.0
        if len(fields) < 8:
            continue
        try:
            values = [float(v) for v in fields[:8]]
        except ValueError:
            continue
        levels.append(values)
    if len(levels) < 2:
        raise ValueError(f"no sounding table found in {path}")
    table = np.array(sorted(levels, key=lambda v: v[1]))
    geopotential_height = table[:, 1]
    height = _EARTH_RADIUS_M * geopotential_height / (_EARTH_RADIUS_M - geopotential_height)
    blowing_from = np.radians(table[:, 6])
    speed = table[:, 7] * speed_unit_m_s
    east = -speed * np.sin(blowing_from)
    north = -speed * np.cos(blowing_from)

    altitude_m = np.asarray(altitude_m, dtype=float)
    inside = altitude_m <= height[-1]
    east_grid = np.where(inside, np.interp(altitude_m, height, east), 0.0)
    north_grid = np.where(inside, np.interp(altitude_m, height, north), 0.0)
    velocity = np.array([enu_to_ecef_vector(e, n, 0.0, lat_deg, lon_deg) for e, n in zip(east_grid, north_grid)])
    return WindProfile(altitude_m=altitude_m, velocity_ecef=velocity)


def profile_from_gfs(
    subset: GfsWindSubset,
    lat_deg: float,
    lon_deg: float,
    altitude_m: np.ndarray = np.arange(0.0, 30000.0 + 1.0, 500.0),
) -> WindProfile:
    """Build the vertical wind profile at one site (thesis ``wind_interp.m``).

    Each geometric altitude is mapped to pressure with US76. The pressure
    velocity omega is converted to an upward speed with the hydrostatic
    relation w = -omega / (rho g), using the US76 density. Missing values
    (pressure outside the GFS levels, e.g. omega above 100 hPa or the surface
    below 1000 hPa) are set to zero.

    Args:
        subset (GfsWindSubset): GFS fields around the site.
        lat_deg (float): Latitude of the profile [deg].
        lon_deg (float): Longitude of the profile [deg].
        altitude_m (np.ndarray): Geometric altitudes of the profile [m].

    Returns:
        WindProfile: Wind in ECEF axes.
    """
    velocity = np.zeros((len(altitude_m), 3))
    for k, z in enumerate(altitude_m):
        east, north, omega = subset.wind_enu(lat_deg, lon_deg, us76_pressure(float(z)))
        up = -omega / (us76_density(float(z)) * G0)
        east, north, up = (0.0 if np.isnan(c) else c for c in (east, north, up))
        velocity[k] = enu_to_ecef_vector(east, north, up, lat_deg, lon_deg % 360.0)
    # zero above the top, as in the thesis (no taper), so that the thesis is reproduced
    return WindProfile(altitude_m=np.asarray(altitude_m, dtype=float), velocity_ecef=velocity, taper_m=0.0)


# Wind error -------------------------------------------------------------------------------

WIND_ERROR_KEYS = ("wind_speed_factor", "wind_direction_offset_deg", "wind_east_offset_m_s", "wind_north_offset_m_s")
"""Names of the drawn wind-error values in a run's inputs (:attr:`FallResult.inputs`)."""


@dataclass(frozen=True)
class WindError:
    """Error of a wind profile, drawn once per Monte Carlo run and applied at every height (issue #4).

    A weather model's wind is wrong by a similar amount over a deep layer, not independently at each level; an
    error drawn per level averages out over the fall. Each run therefore draws one value of each quantity, uniform
    in its range, and shifts the whole profile with it (:func:`perturbed_wind`). A range of None is not drawn.

    Attributes:
        speed_factor (tuple[float, float] | None): Range of a factor on the horizontal wind.
        direction_offset_deg (tuple[float, float] | None): Range of a turn of the horizontal wind [deg],
            clockwise seen from above (positive: the wind veers).
        offset_m_s (tuple[float, float] | None): Range of an offset added to the east and to the north wind
            [m/s], each drawn separately.
        source (str): Where the ranges come from.
    """

    speed_factor: tuple[float, float] | None = None
    direction_offset_deg: tuple[float, float] | None = None
    offset_m_s: tuple[float, float] | None = None
    source: str = ""

    def draw(self, rng: np.random.Generator) -> dict[str, float]:
        """Draw the error of one run.

        Args:
            rng (np.random.Generator): Random generator of the run.

        Returns:
            dict[str, float]: The drawn values by name (keys of :data:`WIND_ERROR_KEYS`).
        """
        values = {}
        if self.speed_factor is not None:
            values["wind_speed_factor"] = float(rng.uniform(*self.speed_factor))
        if self.direction_offset_deg is not None:
            values["wind_direction_offset_deg"] = float(rng.uniform(*self.direction_offset_deg))
        if self.offset_m_s is not None:
            east, north = rng.uniform(*self.offset_m_s, size=2)
            values.update(wind_east_offset_m_s=float(east), wind_north_offset_m_s=float(north))
        return values


def perturbed_wind(wind: WindProfile, values: dict, lat_deg: float, lon_deg: float) -> WindProfile:
    """The profile with a drawn wind error applied at every height.

    The horizontal wind is turned by ``wind_direction_offset_deg`` (clockwise seen from above), scaled by
    ``wind_speed_factor``, and ``wind_east_offset_m_s`` and ``wind_north_offset_m_s`` are added. The vertical wind
    and the altitude grid are kept. Missing keys leave that part unchanged; other keys are ignored, so the inputs of
    a run can be passed as they are.

    Args:
        wind (WindProfile): Profile to perturb.
        values (dict): Drawn values by name (:meth:`WindError.draw`, or a run's inputs).
        lat_deg (float): Latitude of the site whose east and north axes are used [deg].
        lon_deg (float): Longitude of the site [deg].

    Returns:
        WindProfile: The perturbed profile; ``wind`` itself if no wind error is in ``values``.
    """
    if not any(key in values for key in WIND_ERROR_KEYS):
        return wind
    factor = float(values.get("wind_speed_factor", 1.0))
    turn = math.radians(float(values.get("wind_direction_offset_deg", 0.0)))
    axes = np.array([enu_to_ecef_vector(*row, lat_deg, lon_deg) for row in np.eye(3)])  # rows: east, north, up in ECEF
    east, north, up = (wind.velocity_ecef @ axes.T).T
    east, north = (
        factor * (east * math.cos(turn) + north * math.sin(turn)) + float(values.get("wind_east_offset_m_s", 0.0)),
        factor * (north * math.cos(turn) - east * math.sin(turn)) + float(values.get("wind_north_offset_m_s", 0.0)),
    )
    velocity = np.column_stack([east, north, up]) @ axes
    return WindProfile(altitude_m=wind.altitude_m, velocity_ecef=velocity, taper_m=wind.taper_m)
