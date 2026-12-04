"""ERA5 winds: hourly 0.25 deg reanalysis on 37 pressure levels, reduced to one vertical profile.

ERA5 (Hersbach et al. 2020) is the automated wind source of the model (see
docs/wind.md). A small box of pressure-level fields around the fall site is
fetched for the two whole hours that bracket the event: first from the
public ARCO-ERA5 Zarr store on Google Cloud (anonymous, no account), and
otherwise from the Copernicus Climate Data Store (CDS) API. The box is
cached as a compressed ``.npz`` file that needs only NumPy to read.

The profile at one site is built level by level, without a standard
atmosphere:

1. u, v, omega, temperature and geopotential are interpolated bilinearly in
   (latitude, longitude) and linearly in time on each pressure level.
2. The geopotential Phi gives the geopotential height Z = Phi / g0 and the
   geometric height above mean sea level h = R Z / (R - Z), with R the mean
   Earth radius used by ECMWF.
3. The pressure velocity is converted with the hydrostatic relation
   w = -omega / (rho g(h)), with rho = p / (R_d T) and
   g(h) = g0 (R / (R + h))^2, the gravity that defines Z.
4. The level values are interpolated linearly in height onto a uniform
   altitude grid (default every 500 m up to the top level, about 48 km), and
   the ENU wind is rotated to ECEF as in :mod:`.wind`. Above the top the wind
   falls linearly to zero over a few kilometres (issue #40).

The heavy dependencies (xarray, zarr, gcsfs, numcodecs, cdsapi) are
imported only inside the fetch functions, so the package imports without
them.
"""

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
import json
import math
from pathlib import Path
import struct
import tempfile
import warnings

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .constants import G0
from .geodesy import enu_to_ecef_vector
from .wind import DEFAULT_TAPER_M, WindProfile

ARCO_ERA5_STORE = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
"""ARCO-ERA5 analysis-ready store: 37 pressure levels, hourly, 0.25 deg (Carver et al. 2023)."""

CDS_DATASET = "reanalysis-era5-pressure-levels"
"""Copernicus CDS dataset of ERA5 hourly data on pressure levels (doi:10.24381/cds.bd0915c6)."""

ERA5_PRESSURE_LEVELS_HPA = (
    1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 125, 150, 175, 200, 225, 250, 300, 350,
    400, 450, 500, 550, 600, 650, 700, 750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000,
)  # fmt: skip
"""The 37 ERA5 pressure levels [hPa]."""

ERA5_FIELDS = ("east", "north", "omega", "temperature", "geopotential")
"""Names of the field arrays of :class:`Era5WindSubset`."""

ARCO_VARIABLES = {
    "east": "u_component_of_wind",
    "north": "v_component_of_wind",
    "omega": "vertical_velocity",
    "temperature": "temperature",
    "geopotential": "geopotential",
}
"""ARCO-ERA5 array names (also the CDS request names) of each field."""

CDS_NETCDF_VARIABLES = {"east": "u", "north": "v", "omega": "w", "temperature": "t", "geopotential": "z"}
"""ECMWF short names of each field in the NetCDF files of the CDS."""

EARTH_RADIUS_M = 6371229.0
"""Mean Earth radius used by ECMWF (IFS, earthkit-meteo) for geopotential height [m]."""

R_DRY_AIR = 287.0597
"""Gas constant of dry air used by ECMWF [J kg^-1 K^-1]."""

GRID_STEP_DEG = 0.25
"""ERA5 grid spacing [deg]."""

DEFAULT_CACHE_DIR = Path.home() / ".cache" / "meteorfall" / "era5"
"""Default directory of the cached subsets."""

ERA5_ATTRIBUTION = (
    "Contains modified Copernicus Climate Change Service information {year}: ERA5 hourly data on pressure "
    "levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6), licensed under CC-BY 4.0. "
    "Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus "
    "information or data it contains."
)
"""Attribution stored with every subset; ``{year}`` is the year of retrieval."""

_BLOSC_HEADER_BYTES = 16
_BLOSC_MEMCPYED = 0x02

RangeFetcher = Callable[[list[str], list[int], list[int]], list[bytes]]
"""Reads byte ranges ``[start, end)`` of several objects, e.g. ``gcsfs`` ``cat_ranges``."""


def _attribution() -> str:
    return ERA5_ATTRIBUTION.format(year=datetime.now(timezone.utc).year)


def _naive_utc(epoch: datetime) -> datetime:
    """Return ``epoch`` as a naive UTC datetime (naive input is taken as UTC)."""
    if epoch.tzinfo is not None:
        return epoch.astimezone(timezone.utc).replace(tzinfo=None)
    return epoch


def bracketing_hours(epoch_utc: datetime) -> tuple[datetime, datetime]:
    """The two whole hours that bracket an event.

    Args:
        epoch_utc (datetime): Event time (UTC; naive is taken as UTC).

    Returns:
        tuple[datetime, datetime]: The hour at or before the event and the next hour (naive UTC).
    """
    first = _naive_utc(epoch_utc).replace(minute=0, second=0, microsecond=0)
    return first, first + timedelta(hours=1)


def geometric_height_from_geopotential(geopotential_m2_s2: np.ndarray | float) -> np.ndarray | float:
    """Geometric height above mean sea level from geopotential.

    Z = Phi / g0 is the geopotential height; with gravity falling off as
    g0 (R / (R + h))^2 the geometric height is h = R Z / (R - Z). The
    latitude dependence of gravity is neglected (about 0.04 %, 11 m at 30 km
    at 42 deg latitude).

    Args:
        geopotential_m2_s2 (np.ndarray | float): Geopotential Phi [m^2 s^-2].

    Returns:
        np.ndarray | float: Geometric height [m].
    """
    geopotential_height = np.asarray(geopotential_m2_s2, dtype=float) / G0
    return EARTH_RADIUS_M * geopotential_height / (EARTH_RADIUS_M - geopotential_height)


def gravity_at_height(height_m: np.ndarray | float) -> np.ndarray | float:
    """Gravity g0 (R / (R + h))^2 [m/s^2] consistent with :func:`geometric_height_from_geopotential`.

    Args:
        height_m (np.ndarray | float): Geometric height [m].

    Returns:
        np.ndarray | float: Gravitational acceleration [m/s^2].
    """
    return G0 * (EARTH_RADIUS_M / (EARTH_RADIUS_M + np.asarray(height_m, dtype=float))) ** 2


def vertical_speed_from_omega(
    omega_pa_s: np.ndarray | float,
    pressure_pa: np.ndarray | float,
    temperature_k: np.ndarray | float,
    height_m: np.ndarray | float,
) -> np.ndarray | float:
    """Upward speed from pressure velocity with the hydrostatic relation w = -omega / (rho g).

    The density is that of dry air, rho = p / (R_d T); the virtual
    temperature correction (below 0.5 % in winter) is neglected.

    Args:
        omega_pa_s (np.ndarray | float): Pressure velocity omega = Dp/Dt [Pa/s], positive downward.
        pressure_pa (np.ndarray | float): Pressure [Pa].
        temperature_k (np.ndarray | float): Temperature [K].
        height_m (np.ndarray | float): Geometric height, for gravity [m].

    Returns:
        np.ndarray | float: Upward speed [m/s].
    """
    density = np.asarray(pressure_pa, dtype=float) / (R_DRY_AIR * np.asarray(temperature_k, dtype=float))
    return -np.asarray(omega_pa_s, dtype=float) / (density * gravity_at_height(height_m))


@dataclass(frozen=True)
class Era5Column:
    """ERA5 values on the pressure levels at one site and time, ordered by height.

    Attributes:
        pressure_pa (np.ndarray): Pressure levels [Pa], descending.
        height_m (np.ndarray): Geometric height above mean sea level [m], ascending.
        east_m_s (np.ndarray): Eastward wind [m/s].
        north_m_s (np.ndarray): Northward wind [m/s].
        up_m_s (np.ndarray): Upward wind from omega [m/s].
        temperature_k (np.ndarray): Temperature [K].
    """

    pressure_pa: np.ndarray
    height_m: np.ndarray
    east_m_s: np.ndarray
    north_m_s: np.ndarray
    up_m_s: np.ndarray
    temperature_k: np.ndarray


@dataclass(frozen=True)
class Era5WindSubset:
    """ERA5 pressure-level fields in a small box around a fall site, at the two bracketing hours.

    Field arrays have shape (time, level, lat, lon) = (2, n_level, n_lat, n_lon).

    Attributes:
        lat_deg (np.ndarray): Latitudes [deg], ascending.
        lon_deg (np.ndarray): Longitudes [deg], ascending and continuous (they
            may leave [0, 360) when the box crosses the prime meridian).
        pressure_pa (np.ndarray): Pressure levels [Pa], ascending.
        time_utc (np.ndarray): The two hours, ``datetime64[s]`` (UTC).
        epoch_utc (datetime): Event time (naive UTC).
        east (np.ndarray): Eastward wind u [m/s].
        north (np.ndarray): Northward wind v [m/s].
        omega (np.ndarray): Pressure velocity [Pa/s], positive downward.
        temperature (np.ndarray): Temperature [K].
        geopotential (np.ndarray): Geopotential Phi [m^2 s^-2].
        source (str): Where the data came from.
        attribution (str): Copernicus licence attribution of the data.
    """

    lat_deg: np.ndarray
    lon_deg: np.ndarray
    pressure_pa: np.ndarray
    time_utc: np.ndarray
    epoch_utc: datetime
    east: np.ndarray
    north: np.ndarray
    omega: np.ndarray
    temperature: np.ndarray
    geopotential: np.ndarray
    source: str = ""
    attribution: str = field(default_factory=_attribution)

    def __post_init__(self) -> None:
        for name in ("lat_deg", "lon_deg", "pressure_pa"):
            values = np.asarray(getattr(self, name), dtype=float)
            if values.ndim != 1 or values.size < 2 or np.any(np.diff(values) <= 0.0):
                raise ValueError(f"{name} must be strictly ascending with at least two values")
            object.__setattr__(self, name, values)
        times = np.asarray(self.time_utc, dtype="datetime64[s]")
        if times.shape != (2,) or times[1] <= times[0]:
            raise ValueError("time_utc must hold two ascending times")
        object.__setattr__(self, "time_utc", times)
        object.__setattr__(self, "epoch_utc", _naive_utc(self.epoch_utc))
        shape = (2, self.pressure_pa.size, self.lat_deg.size, self.lon_deg.size)
        for name in ERA5_FIELDS:
            values = np.asarray(getattr(self, name))
            if values.shape != shape:
                raise ValueError(f"{name} has shape {values.shape}, expected {shape}")
            object.__setattr__(self, name, values)

    @classmethod
    def load(cls, path: Path) -> "Era5WindSubset":
        """Load a subset saved with :meth:`save`."""
        with np.load(path) as data:
            return cls(
                lat_deg=data["lat_deg"],
                lon_deg=data["lon_deg"],
                pressure_pa=data["pressure_pa"],
                time_utc=data["time_utc"],
                epoch_utc=data["epoch_utc"].astype("datetime64[us]").item(),
                east=data["east"],
                north=data["north"],
                omega=data["omega"],
                temperature=data["temperature"],
                geopotential=data["geopotential"],
                source=str(data["source"]),
                attribution=str(data["attribution"]),
            )

    def save(self, path: Path) -> None:
        """Save the subset as a compressed ``.npz`` file (fields as float32, no pickled objects)."""
        np.savez_compressed(
            path,
            lat_deg=self.lat_deg,
            lon_deg=self.lon_deg,
            pressure_pa=self.pressure_pa,
            time_utc=self.time_utc,
            epoch_utc=np.datetime64(self.epoch_utc, "us"),
            source=np.array(self.source),
            attribution=np.array(self.attribution),
            **{name: np.asarray(getattr(self, name), dtype=np.float32) for name in ERA5_FIELDS},
        )

    def time_weight(self, epoch_utc: datetime | None = None) -> float:
        """Linear interpolation weight of the second hour at ``epoch_utc`` (default: the event).

        Raises:
            ValueError: If the time is outside the two hours.
        """
        epoch = self.epoch_utc if epoch_utc is None else _naive_utc(epoch_utc)
        first, second = self.time_utc
        weight = float((np.datetime64(epoch, "us") - first) / (second - first))
        if not 0.0 <= weight <= 1.0:
            raise ValueError(f"{epoch} UTC is outside the subset hours {first} to {second}")
        return weight

    def box_longitude(self, lon_deg: float) -> float:
        """Longitude [deg] shifted by whole turns into the range of :attr:`lon_deg`."""
        return float(self.lon_deg[0] + (lon_deg - self.lon_deg[0]) % 360.0)

    def column(self, lat_deg: float, lon_deg: float, epoch_utc: datetime | None = None) -> Era5Column:
        """ERA5 level values at one site and time.

        Fields are interpolated bilinearly in (latitude, longitude) and
        linearly in time on each level; heights come from the geopotential
        and the upward speed from omega, temperature and pressure.

        Args:
            lat_deg (float): Latitude [deg].
            lon_deg (float): Longitude [deg] (any range).
            epoch_utc (datetime | None): Time (UTC); default the event time of the subset.

        Returns:
            Era5Column: Level values ordered by height.

        Raises:
            ValueError: If the site is outside the box or the time outside the two hours.
        """
        weight = self.time_weight(epoch_utc)
        lon = self.box_longitude(lon_deg)
        if not (self.lat_deg[0] <= lat_deg <= self.lat_deg[-1] and self.lon_deg[0] <= lon <= self.lon_deg[-1]):
            raise ValueError(
                f"site ({lat_deg:.3f}, {lon_deg:.3f}) deg is outside the ERA5 box "
                f"lat {self.lat_deg[0]:.2f}..{self.lat_deg[-1]:.2f}, lon {self.lon_deg[0]:.2f}..{self.lon_deg[-1]:.2f}"
            )
        fields = np.stack([np.asarray(getattr(self, name), dtype=float) for name in ERA5_FIELDS])
        interpolator = RegularGridInterpolator((self.lat_deg, self.lon_deg), np.moveaxis(fields, (3, 4), (0, 1)))
        at_site = interpolator(np.array([[lat_deg, lon]]))[0]  # (field, time, level)
        east, north, omega, temperature, geopotential = at_site[:, 0] + weight * (at_site[:, 1] - at_site[:, 0])
        height = geometric_height_from_geopotential(geopotential)
        up = vertical_speed_from_omega(omega, self.pressure_pa, temperature, height)
        order = np.argsort(height)
        return Era5Column(
            pressure_pa=self.pressure_pa[order],
            height_m=height[order],
            east_m_s=east[order],
            north_m_s=north[order],
            up_m_s=up[order],
            temperature_k=temperature[order],
        )


ERA5_SURFACE_FIELDS = ("surface_pressure", "surface_geopotential", "east_10m", "north_10m", "east_100m", "north_100m")
"""Names of the field arrays of :class:`Era5SurfaceSubset`."""

ARCO_SURFACE_VARIABLES = {
    "surface_pressure": "surface_pressure",
    "surface_geopotential": "geopotential_at_surface",
    "east_10m": "10m_u_component_of_wind",
    "north_10m": "10m_v_component_of_wind",
    "east_100m": "100m_u_component_of_wind",
    "north_100m": "100m_v_component_of_wind",
}
"""ARCO-ERA5 array names of the single-level fields."""


@dataclass(frozen=True)
class Era5SurfaceColumn:
    """ERA5 near-surface values at one site and time.

    Attributes:
        surface_pressure_pa (float): Surface pressure [Pa].
        ground_height_m (float): Height of the ERA5 ground (model orography, ~30 km
            resolution) above mean sea level [m].
        east_10m (float): Eastward wind 10 m above the ground [m/s].
        north_10m (float): Northward wind 10 m above the ground [m/s].
        east_100m (float): Eastward wind 100 m above the ground [m/s].
        north_100m (float): Northward wind 100 m above the ground [m/s].
    """

    surface_pressure_pa: float
    ground_height_m: float
    east_10m: float
    north_10m: float
    east_100m: float
    north_100m: float


@dataclass(frozen=True)
class Era5SurfaceSubset:
    """ERA5 single-level fields near the ground, in a box around a site, at the two bracketing hours.

    The pressure levels end at 1000 hPa, which can lie below the ground
    (values there are extrapolated by ECMWF) or above it. These fields give
    the bottom of the profile: the surface pressure, the ERA5 ground height,
    and the winds 10 m and 100 m above the ground. Field arrays have shape
    (time, lat, lon).

    Attributes:
        lat_deg (np.ndarray): Latitudes [deg], ascending.
        lon_deg (np.ndarray): Longitudes [deg], ascending and continuous.
        time_utc (np.ndarray): The two hours, ``datetime64[s]`` (UTC).
        surface_pressure (np.ndarray): Surface pressure [Pa].
        surface_geopotential (np.ndarray): Geopotential of the ground [m^2 s^-2].
        east_10m, north_10m, east_100m, north_100m (np.ndarray): Wind components [m/s].
        source (str): Where the data came from.
        attribution (str): Copernicus licence attribution of the data.
    """

    lat_deg: np.ndarray
    lon_deg: np.ndarray
    time_utc: np.ndarray
    surface_pressure: np.ndarray
    surface_geopotential: np.ndarray
    east_10m: np.ndarray
    north_10m: np.ndarray
    east_100m: np.ndarray
    north_100m: np.ndarray
    source: str = ""
    attribution: str = field(default_factory=_attribution)

    @classmethod
    def load(cls, path: Path) -> "Era5SurfaceSubset":
        """Load a subset saved with :meth:`save`."""
        with np.load(path) as data:
            return cls(
                **{name: data[name] for name in ("lat_deg", "lon_deg", "time_utc", *ERA5_SURFACE_FIELDS)},
                source=str(data["source"]),
                attribution=str(data["attribution"]),
            )

    def save(self, path: Path) -> None:
        """Save as a compressed ``.npz`` file (fields as float32, no pickled objects)."""
        np.savez_compressed(
            path,
            lat_deg=np.asarray(self.lat_deg, dtype=float),
            lon_deg=np.asarray(self.lon_deg, dtype=float),
            time_utc=np.asarray(self.time_utc, dtype="datetime64[s]"),
            source=np.array(self.source),
            attribution=np.array(self.attribution),
            **{name: np.asarray(getattr(self, name), dtype=np.float32) for name in ERA5_SURFACE_FIELDS},
        )

    def column(self, lat_deg: float, lon_deg: float, epoch_utc: datetime) -> Era5SurfaceColumn:
        """Near-surface values at one site and time (bilinear in space, linear in time)."""
        times = np.asarray(self.time_utc, dtype="datetime64[s]")
        weight = float((np.datetime64(_naive_utc(epoch_utc), "us") - times[0]) / (times[1] - times[0]))
        if not 0.0 <= weight <= 1.0:
            raise ValueError(f"{epoch_utc} UTC is outside the surface subset hours {times[0]} to {times[1]}")
        lon = float(self.lon_deg[0] + (lon_deg - self.lon_deg[0]) % 360.0)
        fields = np.stack([np.asarray(getattr(self, name), dtype=float) for name in ERA5_SURFACE_FIELDS])
        interpolator = RegularGridInterpolator((self.lat_deg, self.lon_deg), np.moveaxis(fields, (2, 3), (0, 1)))
        at_site = interpolator(np.array([[lat_deg, lon]]))[0]  # (field, time)
        values = at_site[:, 0] + weight * (at_site[:, 1] - at_site[:, 0])
        pressure, geopotential, east_10m, north_10m, east_100m, north_100m = (float(v) for v in values)
        return Era5SurfaceColumn(
            pressure, float(geometric_height_from_geopotential(geopotential)), east_10m, north_10m, east_100m, north_100m
        )


def fetch_arco_era5_surface(
    lat_deg: float, lon_deg: float, epoch_utc: datetime, box_deg: float = 1.0
) -> Era5SurfaceSubset:
    """Fetch the ERA5 single-level fields near the ground from ARCO-ERA5 (anonymous).

    Each variable is stored one global field per hour, a few MB, so a plain
    xarray read is used.

    Args:
        lat_deg (float): Latitude of the site [deg].
        lon_deg (float): Longitude of the site [deg].
        epoch_utc (datetime): Event time (UTC); the two bracketing hours are fetched.
        box_deg (float): Half-width of the box [deg].

    Returns:
        Era5SurfaceSubset: The fields.
    """
    import xarray as xr

    first, second = bracketing_hours(epoch_utc)
    dataset = xr.open_zarr(ARCO_ERA5_STORE, chunks=None, storage_options={"token": "anon"})
    n_steps = int(round(box_deg / GRID_STEP_DEG))
    lat_index = int(round((90.0 - lat_deg) / GRID_STEP_DEG))
    lat_rows = np.arange(lat_index - n_steps, lat_index + n_steps + 1)[::-1]  # ascending latitude
    lon_center = int(round((lon_deg % 360.0) / GRID_STEP_DEG))
    lon_offsets = np.arange(-n_steps, n_steps + 1)
    lon_columns = (lon_center + lon_offsets) % 1440
    hours = [np.datetime64(first, "s"), np.datetime64(second, "s")]
    fields = {}
    for name, variable in ARCO_SURFACE_VARIABLES.items():
        array = dataset[variable].sel(time=hours).isel(latitude=lat_rows, longitude=lon_columns)
        fields[name] = np.asarray(array.values, dtype=float)
    return Era5SurfaceSubset(
        lat_deg=90.0 - lat_rows * GRID_STEP_DEG,
        lon_deg=(lon_center + lon_offsets) * GRID_STEP_DEG,
        time_utc=np.array(hours, dtype="datetime64[s]"),
        source=f"ARCO-ERA5 (ERA5) {ARCO_ERA5_STORE}, retrieved {datetime.now(timezone.utc):%Y-%m-%d}",
        **fields,
    )


def profile_from_era5(
    subset: Era5WindSubset,
    lat_deg: float,
    lon_deg: float,
    altitude_m: np.ndarray | None = None,
    epoch_utc: datetime | None = None,
    surface: Era5SurfaceSubset | None = None,
    taper_m: float = DEFAULT_TAPER_M,
) -> WindProfile:
    """Build the vertical wind profile at one site from ERA5.

    The level values of :meth:`Era5WindSubset.column` are interpolated
    linearly in geometric height. By default the altitude grid runs every
    500 m from 0 km to the highest multiple of 500 m at or below the top level
    (1 hPa, about 48 km; issue #40). Above the top of the grid the wind falls
    linearly to zero over ``taper_m`` (:class:`WindProfile`). A grid given in
    ``altitude_m`` that reaches above the top level gets the same taper,
    starting at the top level.

    Near the ground the pressure levels are not enough: 1000 hPa can lie
    below the ground (ECMWF extrapolates values there) or above it. With
    ``surface``, levels at a pressure above the surface pressure are dropped
    and the bottom of the profile is the 10 m and 100 m wind above the ERA5
    ground; below 10 m the 10 m wind is kept. Without it, the lowest level's
    wind is kept down to the ground.

    Args:
        subset (Era5WindSubset): ERA5 pressure-level fields around the site.
        lat_deg (float): Latitude of the profile [deg].
        lon_deg (float): Longitude of the profile [deg].
        altitude_m (np.ndarray | None): Uniform, ascending geometric altitudes of the profile [m];
            default every 500 m from 0 to the top level (:func:`default_altitude_grid`).
        epoch_utc (datetime | None): Time (UTC); default the event time of the subset.
        surface (Era5SurfaceSubset | None): ERA5 near-surface fields at the same hours.
        taper_m (float): Height above the top over which the wind falls to zero [m].

    Returns:
        WindProfile: Wind in ECEF axes.
    """
    column = subset.column(lat_deg, lon_deg, epoch_utc)
    heights, east, north, up = column.height_m, column.east_m_s, column.north_m_s, column.up_m_s
    if surface is not None:
        near = surface.column(lat_deg, lon_deg, subset.epoch_utc if epoch_utc is None else epoch_utc)
        above = (column.pressure_pa < near.surface_pressure_pa) & (column.height_m > near.ground_height_m + 100.0)
        heights = np.concatenate([[near.ground_height_m + 10.0, near.ground_height_m + 100.0], heights[above]])
        east = np.concatenate([[near.east_10m, near.east_100m], east[above]])
        north = np.concatenate([[near.north_10m, near.north_100m], north[above]])
        up = np.concatenate([[0.0, 0.0], up[above]])
    top = float(heights[-1])
    altitude = default_altitude_grid(top) if altitude_m is None else np.asarray(altitude_m, dtype=float)
    # 1 at and below the top level, falling linearly to 0 over taper_m above it (np.interp holds the top value)
    above = np.maximum(altitude - top, 0.0)
    scale = np.clip(1.0 - above / taper_m, 0.0, 1.0) if taper_m > 0.0 else (above == 0.0).astype(float)
    components = [np.interp(altitude, heights, values) * scale for values in (east, north, up)]
    velocity = np.array(
        [enu_to_ecef_vector(e, n, u, lat_deg, lon_deg % 360.0) for e, n, u in zip(*components, strict=True)]
    )
    return WindProfile(altitude_m=altitude, velocity_ecef=velocity, taper_m=taper_m)


PROFILE_STEP_M = 500.0
"""Spacing of the default altitude grid of an ERA5 profile [m] (as the GFS profile of the thesis)."""


def default_altitude_grid(top_m: float, step_m: float = PROFILE_STEP_M) -> np.ndarray:
    """Altitudes every ``step_m`` from 0 to the highest multiple of ``step_m`` at or below ``top_m`` [m].

    The nodes below 30 km are those of the former 0-30 km grid, so the winds there do not change (issue #40).
    """
    return np.arange(0.0, math.floor(top_m / step_m) * step_m + 1.0, step_m)


def cache_path(
    cache_dir: Path, lat_deg: float, lon_deg: float, epoch_utc: datetime, box_deg: float = 1.0
) -> Path:
    """Cache file of the subset of one event and site.

    Args:
        cache_dir (Path): Cache directory.
        lat_deg (float): Latitude of the box centre [deg].
        lon_deg (float): Longitude of the box centre [deg].
        epoch_utc (datetime): Event time (UTC).
        box_deg (float): Half-width of the box [deg].

    Returns:
        Path: ``<cache_dir>/era5_<YYYYmmddTHHMMSS>_<lat>_<lon>_box<box>.npz``.
    """
    epoch = _naive_utc(epoch_utc)
    lon = (lon_deg + 180.0) % 360.0 - 180.0
    return Path(cache_dir) / f"era5_{epoch:%Y%m%dT%H%M%S}_{lat_deg:+08.3f}_{lon:+09.3f}_box{box_deg:.2f}.npz"


def fetch_era5(
    lat_deg: float,
    lon_deg: float,
    epoch_utc: datetime,
    box_deg: float = 1.0,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    source: str = "auto",
    refresh: bool = False,
) -> Era5WindSubset:
    """Fetch ERA5 around a fall site at the two hours that bracket the event, with a cache.

    A cached subset is returned when present. Otherwise the data are read
    from ARCO-ERA5 (anonymous, no account) and, if that fails or the date
    is outside its coverage, from the Copernicus CDS API (needs ``cdsapi``,
    ``h5netcdf`` and a key in ``~/.cdsapirc``). The result is saved in the
    cache.

    Args:
        lat_deg (float): Latitude of the box centre [deg].
        lon_deg (float): Longitude of the box centre [deg].
        epoch_utc (datetime): Event time (UTC; naive is taken as UTC).
        box_deg (float): Half-width of the box [deg]; grid points within
            ``box_deg`` of the centre are kept (at least the grid step, 0.25 deg).
        cache_dir (Path): Cache directory.
        source (str): ``"auto"`` (ARCO, then CDS), ``"arco"`` or ``"cds"``.
        refresh (bool): Fetch again even if the subset is cached.

    Returns:
        Era5WindSubset: The fields around the site.

    Raises:
        ValueError: If ``source`` or ``box_deg`` is invalid.
        RuntimeError: If no source could provide the data (``source="auto"``).
    """
    if source not in ("auto", "arco", "cds"):
        raise ValueError(f"source must be 'auto', 'arco' or 'cds', not {source!r}")
    if box_deg < GRID_STEP_DEG:
        raise ValueError(f"box_deg must be at least the ERA5 grid step, {GRID_STEP_DEG} deg")
    path = cache_path(cache_dir, lat_deg, lon_deg, epoch_utc, box_deg)
    if path.exists() and not refresh:
        return Era5WindSubset.load(path)

    subset = None
    errors = []
    if source in ("auto", "arco"):
        try:
            subset = fetch_arco_era5(lat_deg, lon_deg, epoch_utc, box_deg)
        except Exception as error:  # missing packages, network, coverage: all fall back to the CDS
            if source == "arco":
                raise
            errors.append(f"ARCO-ERA5: {error}")
            warnings.warn(f"ARCO-ERA5 failed ({error}); trying the Copernicus CDS API", RuntimeWarning, stacklevel=2)
    if subset is None:
        try:
            subset = fetch_cds_era5(lat_deg, lon_deg, epoch_utc, box_deg)
        except Exception as error:
            if source == "cds":
                raise
            errors.append(f"CDS: {error}")
            raise RuntimeError("could not fetch ERA5 (see docs/wind.md): " + "; ".join(errors)) from error

    path.parent.mkdir(parents=True, exist_ok=True)
    subset.save(path)
    return subset


def fetch_arco_era5(
    lat_deg: float, lon_deg: float, epoch_utc: datetime, box_deg: float = 1.0, store: str = ARCO_ERA5_STORE
) -> Era5WindSubset:
    """Read the ERA5 box from the public ARCO-ERA5 Zarr store (anonymous Google Cloud access).

    Each chunk of the store holds one hour of one variable on the whole
    globe and all levels (about 120 MB compressed). Only the Blosc blocks
    that contain the box latitudes are fetched (about 15 % of each chunk);
    if that fails, the whole chunks are read with xarray.

    Args:
        lat_deg (float): Latitude of the box centre [deg].
        lon_deg (float): Longitude of the box centre [deg].
        epoch_utc (datetime): Event time (UTC; naive is taken as UTC).
        box_deg (float): Half-width of the box [deg].
        store (str): Zarr store URL.

    Returns:
        Era5WindSubset: The fields around the site.

    Raises:
        LookupError: If the hours are outside the coverage of the store.
    """
    import gcsfs
    import xarray as xr

    epoch = _naive_utc(epoch_utc)
    hours = bracketing_hours(epoch)
    dataset = xr.open_zarr(store, chunks=None, storage_options={"token": "anon"}, consolidated=True)
    product = _arco_product(dataset.attrs, hours, store)
    filesystem = gcsfs.GCSFileSystem(token="anon")
    metadata = json.loads(filesystem.cat_file(f"{store}/.zmetadata"))["metadata"]

    def fetch_ranges(paths: list[str], starts: list[int], ends: list[int]) -> list[bytes]:
        return filesystem.cat_ranges(paths, starts, ends, on_error="raise")

    def read_rows(requests: list[tuple[str, int]], row_first: int, row_last: int) -> dict:
        return _read_arco_rows(fetch_ranges, store, metadata, requests, row_first, row_last)

    retrieved = datetime.now(timezone.utc)
    return _subset_from_dataset(
        dataset,
        ARCO_VARIABLES,
        "time",
        "level",
        epoch,
        lat_deg,
        lon_deg,
        box_deg,
        source=f"ARCO-ERA5 ({product}) {store}, retrieved {retrieved:%Y-%m-%d}",
        read_rows=read_rows,
    )


def fetch_cds_era5(lat_deg: float, lon_deg: float, epoch_utc: datetime, box_deg: float = 1.0) -> Era5WindSubset:
    """Retrieve the ERA5 box from the Copernicus Climate Data Store API.

    Needs ``cdsapi``, a CDS account with the ERA5 licence accepted, a key in
    ``~/.cdsapirc``, and ``h5netcdf`` (or ``netCDF4``) to read the NetCDF
    files. Requests wait in the CDS queue, from seconds to hours.

    Args:
        lat_deg (float): Latitude of the box centre [deg].
        lon_deg (float): Longitude of the box centre [deg].
        epoch_utc (datetime): Event time (UTC; naive is taken as UTC).
        box_deg (float): Half-width of the box [deg].

    Returns:
        Era5WindSubset: The fields around the site.
    """
    import cdsapi
    import xarray as xr

    epoch = _naive_utc(epoch_utc)
    hours = bracketing_hours(epoch)
    lon_centre = (lon_deg + 180.0) % 360.0 - 180.0
    area = [  # north, west, south, east, snapped outward to the grid
        min(90.0, math.ceil((lat_deg + box_deg) / GRID_STEP_DEG) * GRID_STEP_DEG),
        math.floor((lon_centre - box_deg) / GRID_STEP_DEG) * GRID_STEP_DEG,
        max(-90.0, math.floor((lat_deg - box_deg) / GRID_STEP_DEG) * GRID_STEP_DEG),
        math.ceil((lon_centre + box_deg) / GRID_STEP_DEG) * GRID_STEP_DEG,
    ]
    client = cdsapi.Client()
    with tempfile.TemporaryDirectory() as work_dir:
        datasets = []
        for day in sorted({hour.date() for hour in hours}):  # one request per date
            request = {
                "product_type": ["reanalysis"],
                "variable": list(ARCO_VARIABLES.values()),
                "pressure_level": [str(level) for level in ERA5_PRESSURE_LEVELS_HPA],
                "year": [f"{day.year}"],
                "month": [f"{day.month:02d}"],
                "day": [f"{day.day:02d}"],
                "time": [f"{hour:%H}:00" for hour in hours if hour.date() == day],
                "area": area,
                "data_format": "netcdf",
                "download_format": "unarchived",
            }
            target = Path(work_dir) / f"era5_{day:%Y%m%d}.nc"
            client.retrieve(CDS_DATASET, request, str(target))
            try:
                with xr.open_dataset(target) as opened:
                    datasets.append(opened.load())
            except ValueError as error:  # no NetCDF4 backend installed
                message = "reading CDS NetCDF files needs h5netcdf or netCDF4 (pip install h5netcdf)"
                raise ImportError(message) from error
    dataset = datasets[0] if len(datasets) == 1 else xr.concat(datasets, dim="valid_time")
    retrieved = datetime.now(timezone.utc)
    return _subset_from_dataset(
        dataset,
        CDS_NETCDF_VARIABLES,
        "valid_time",
        "pressure_level",
        epoch,
        lat_deg,
        lon_deg,
        box_deg,
        source=f"Copernicus CDS {CDS_DATASET}, retrieved {retrieved:%Y-%m-%d}",
    )


def _arco_product(attributes: dict, hours: Sequence[datetime], store: str) -> str:
    """Check the hours against the store coverage; return ``"ERA5"`` or ``"ERA5T"`` (preliminary).

    The store attributes give inclusive dates: ``valid_time_start``,
    ``valid_time_stop`` (final ERA5) and ``valid_time_stop_era5t``.
    """
    one_day = np.timedelta64(1, "D")
    start = np.datetime64(attributes["valid_time_start"], "D")
    stop_final = np.datetime64(attributes["valid_time_stop"], "D") + one_day
    stop_era5t = attributes.get("valid_time_stop_era5t", attributes["valid_time_stop"])
    stop = max(stop_final, np.datetime64(stop_era5t, "D") + one_day)
    first, last = (np.datetime64(hour, "s") for hour in hours)
    if first < start or last >= stop:
        raise LookupError(
            f"{hours[0]:%Y-%m-%d %H:%M} UTC is outside the ARCO-ERA5 coverage {start} to {stop - one_day} ({store})"
        )
    return "ERA5" if last < stop_final else "ERA5T, preliminary"


def _box_indices(
    grid_lat: np.ndarray, grid_lon: np.ndarray, lat_deg: float, lon_deg: float, box_deg: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Grid points within ``box_deg`` of a site.

    Args:
        grid_lat (np.ndarray): Grid latitudes [deg], any order.
        grid_lon (np.ndarray): Grid longitudes [deg], any range and order.
        lat_deg (float): Site latitude [deg].
        lon_deg (float): Site longitude [deg].
        box_deg (float): Half-width of the box [deg].

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Latitude indices (by
        ascending latitude), longitude indices (by ascending longitude across
        the prime meridian) and the continuous longitudes of the box [deg].
    """
    tolerance = 1e-6
    lat_index = np.flatnonzero(np.abs(grid_lat - lat_deg) <= box_deg + tolerance)
    lat_index = lat_index[np.argsort(grid_lat[lat_index])]
    centre = lon_deg % 360.0
    offset = (grid_lon - centre + 180.0) % 360.0 - 180.0
    lon_index = np.flatnonzero(np.abs(offset) <= box_deg + tolerance)
    lon_index = lon_index[np.argsort(offset[lon_index])]
    turns = np.round((centre + offset[lon_index] - grid_lon[lon_index]) / 360.0)
    lon_box = grid_lon[lon_index] + 360.0 * turns
    if lat_index.size < 2 or lon_index.size < 2:
        raise ValueError(f"fewer than two grid points within {box_deg} deg of ({lat_deg}, {lon_deg})")
    return lat_index, lon_index, lon_box


def _subset_from_dataset(
    dataset,
    variables: dict[str, str],
    time_dim: str,
    level_dim: str,
    epoch_utc: datetime,
    lat_deg: float,
    lon_deg: float,
    box_deg: float,
    source: str,
    read_rows: Callable[[list[tuple[str, int]], int, int], dict] | None = None,
) -> Era5WindSubset:
    """Cut the box and the two hours out of an xarray Dataset of ERA5 pressure-level fields.

    Args:
        dataset (xarray.Dataset): Fields with dimensions ``time_dim``,
            ``level_dim`` [hPa], ``latitude`` and ``longitude``.
        variables (dict[str, str]): Dataset variable of each field of :data:`ERA5_FIELDS`.
        time_dim (str): Name of the time dimension.
        level_dim (str): Name of the pressure-level dimension.
        epoch_utc (datetime): Event time (naive UTC).
        lat_deg (float): Latitude of the box centre [deg].
        lon_deg (float): Longitude of the box centre [deg].
        box_deg (float): Half-width of the box [deg].
        source (str): Description stored in the subset.
        read_rows (Callable | None): Optional fast reader. Given (variable,
            time index) requests and a row range, it returns arrays
            (level, row, all longitudes) in dataset order for the requests
            it could serve; the others are read with xarray.

    Returns:
        Era5WindSubset: The fields around the site.
    """
    hours = bracketing_hours(epoch_utc)
    times = dataset[time_dim].values.astype("datetime64[s]")
    time_index = []
    for hour in hours:
        matches = np.flatnonzero(times == np.datetime64(hour, "s"))
        if matches.size == 0:
            raise LookupError(f"{hour:%Y-%m-%d %H:%M} UTC is not in the data of {source}")
        time_index.append(int(matches[0]))
    grid_lat = dataset["latitude"].values.astype(float)
    grid_lon = dataset["longitude"].values.astype(float)
    lat_index, lon_index, lon_box = _box_indices(grid_lat, grid_lon, lat_deg, lon_deg, box_deg)
    levels_pa = dataset[level_dim].values.astype(float) * 100.0
    level_order = np.argsort(levels_pa)
    row_first, row_last = int(lat_index.min()), int(lat_index.max()) + 1

    rows = {}
    if read_rows is not None:
        requests = [(variable, t) for variable in variables.values() for t in time_index]
        try:
            rows = read_rows(requests, row_first, row_last)
        except Exception as error:  # any problem with the fast path: read whole chunks instead
            message = f"partial read failed ({error}); reading whole chunks with xarray"
            warnings.warn(message, RuntimeWarning, stacklevel=2)

    core = (time_dim, level_dim, "latitude", "longitude")
    fields = {}
    for name, variable in variables.items():
        array = dataset[variable]
        extra = [dim for dim in array.dims if dim not in core]
        if any(array.sizes[dim] != 1 for dim in extra):
            raise ValueError(f"{variable} has extra dimensions {extra}")
        array = array.isel({dim: 0 for dim in extra}).transpose(*core)
        per_time = []
        for t in time_index:
            if (variable, t) in rows:
                values = rows[(variable, t)][:, lat_index - row_first][:, :, lon_index]
            else:
                values = array.isel({time_dim: t, "latitude": lat_index, "longitude": lon_index}).values
            per_time.append(np.asarray(values, dtype=np.float32)[level_order])
        fields[name] = np.stack(per_time)
        if not np.all(np.isfinite(fields[name])):
            raise ValueError(f"{variable} has missing values in {source}")

    return Era5WindSubset(
        lat_deg=grid_lat[lat_index],
        lon_deg=lon_box,
        pressure_pa=levels_pa[level_order],
        time_utc=np.array([np.datetime64(hour, "s") for hour in hours]),
        epoch_utc=epoch_utc,
        source=source,
        **fields,
    )


def _read_arco_rows(
    fetch_ranges: RangeFetcher,
    store: str,
    metadata: dict,
    requests: list[tuple[str, int]],
    row_first: int,
    row_last: int,
) -> dict[tuple[str, int], np.ndarray]:
    """Read latitude rows of whole-globe ARCO chunks (one hour of one variable each).

    Requests whose array is not stored as one Blosc-compressed float32
    chunk per hour are skipped (left to xarray).

    Returns:
        dict[tuple[str, int], np.ndarray]: (level, row, longitude) arrays by (variable, time index).
    """
    keys, served, shapes = [], [], set()
    for variable, time_index in requests:
        array_meta = metadata.get(f"{variable}/.zarray", {})
        dims = metadata.get(f"{variable}/.zattrs", {}).get("_ARRAY_DIMENSIONS")
        shape = array_meta.get("shape", [])
        if (
            array_meta.get("zarr_format") != 2
            or (array_meta.get("compressor") or {}).get("id") != "blosc"
            or array_meta.get("filters")
            or array_meta.get("order") != "C"
            or array_meta.get("dtype") != "<f4"
            or dims != ["time", "level", "latitude", "longitude"]
            or array_meta.get("chunks") != [1, *shape[1:]]
        ):
            continue
        separator = array_meta.get("dimension_separator", ".")
        keys.append(f"{store}/{variable}/" + separator.join([str(time_index), "0", "0", "0"]))
        served.append((variable, time_index))
        shapes.add(tuple(shape[1:]))
    if not keys:
        return {}
    if len(shapes) != 1:
        raise ValueError("ARCO arrays have different shapes")
    arrays = read_blosc_rows(fetch_ranges, keys, shapes.pop(), row_first, row_last)
    return dict(zip(served, arrays, strict=True))


def read_blosc_rows(
    fetch_ranges: RangeFetcher,
    keys: list[str],
    shape: tuple[int, int, int],
    row_first: int,
    row_last: int,
) -> list[np.ndarray]:
    """Read rows of every level from Blosc-compressed float32 chunks, fetching only the blocks needed.

    Blosc (format version 2, as written by numcodecs) compresses a chunk in
    independent blocks and stores their offsets after a 16-byte header. The
    blocks that overlap the rows of each level are fetched with ranged
    reads, repacked with a new header and offsets into a smaller valid Blosc
    frame, and decompressed with numcodecs. Three batched requests are made
    for all chunks: headers, block offsets, blocks.

    Args:
        fetch_ranges (RangeFetcher): Reads byte ranges of objects.
        keys (list[str]): Object paths of the chunks.
        shape (tuple[int, int, int]): (level, row, column) shape of each chunk, C order.
        row_first (int): First row to read.
        row_last (int): Row after the last one to read.

    Returns:
        list[np.ndarray]: One float32 array (level, row_last - row_first, column) per key.

    Raises:
        ValueError: If a chunk is not a Blosc frame of the expected size.
    """
    from numcodecs import blosc

    itemsize = 4
    n_level, n_row, n_column = shape
    expected_bytes = n_level * n_row * n_column * itemsize
    n_keys = len(keys)
    headers = fetch_ranges(keys, [0] * n_keys, [_BLOSC_HEADER_BYTES] * n_keys)
    layouts = []
    for key, header in zip(keys, headers, strict=True):
        flags, typesize = header[2], header[3]
        nbytes, blocksize, cbytes = struct.unpack("<iii", header[4:16])
        if nbytes != expected_bytes or typesize != itemsize or flags & _BLOSC_MEMCPYED or blocksize <= 0:
            raise ValueError(f"{key} is not a Blosc chunk of {expected_bytes} bytes of float32")
        layouts.append((bytes(header), nbytes, blocksize, cbytes, -(-nbytes // blocksize)))
    offset_blobs = fetch_ranges(
        keys, [_BLOSC_HEADER_BYTES] * n_keys, [_BLOSC_HEADER_BYTES + 4 * layout[4] for layout in layouts]
    )

    # Blocks may be stored out of order (multithreaded compression): a block ends where the next stored one starts.
    plans = []
    paths, starts, ends = [], [], []
    for key, layout, offset_blob in zip(keys, layouts, offset_blobs, strict=True):
        _, nbytes, blocksize, cbytes, n_blocks = layout
        block_start = np.frombuffer(offset_blob, dtype="<i4").astype(np.int64)
        stored = np.sort(block_start)
        next_start = dict(zip(stored.tolist(), np.append(stored[1:], cbytes).tolist(), strict=True))
        spans = []
        for level in range(n_level):
            first_byte = (level * n_row + row_first) * n_column * itemsize
            end_byte = (level * n_row + row_last) * n_column * itemsize
            first, last = first_byte // blocksize, (end_byte - 1) // blocksize
            if first == n_blocks - 1 and nbytes % blocksize and first > 0:
                first -= 1  # Blosc rejects a frame shorter than one block: add the previous block
            spans.append((first_byte, end_byte, first, last))
        needed = sorted({block for *_, first, last in spans for block in range(first, last + 1)})
        for block in needed:
            paths.append(key)
            starts.append(int(block_start[block]))
            ends.append(next_start[int(block_start[block])])
        plans.append((spans, needed))
    blobs = iter(fetch_ranges(paths, starts, ends))

    arrays = []
    for layout, (spans, needed) in zip(layouts, plans, strict=True):
        header, nbytes, blocksize, _, _ = layout
        blocks = {block: next(blobs) for block in needed}
        out = np.empty((n_level, row_last - row_first, n_column), dtype=np.float32)
        for level, (first_byte, end_byte, first, last) in enumerate(spans):
            payload = [blocks[block] for block in range(first, last + 1)]
            raw_bytes = min((last + 1) * blocksize, nbytes) - first * blocksize
            table_bytes = _BLOSC_HEADER_BYTES + 4 * len(payload)
            offsets = table_bytes + np.concatenate([[0], np.cumsum([len(p) for p in payload])[:-1]])
            frame = b"".join(
                [
                    header[:4],
                    struct.pack("<iii", raw_bytes, blocksize, table_bytes + sum(len(p) for p in payload)),
                    offsets.astype("<i4").tobytes(),
                    *payload,
                ]
            )
            raw = np.frombuffer(blosc.decompress(frame), dtype="<f4")
            local = (first_byte - first * blocksize) // itemsize
            rows = raw[local : local + (end_byte - first_byte) // itemsize]
            out[level] = rows.reshape(row_last - row_first, n_column)
        arrays.append(out)
    return arrays
