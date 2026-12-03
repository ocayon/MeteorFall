"""Terrain: the height of the ground under a strewn field.

Stones land where their path meets the terrain, not a flat plane. The
terrain comes from the AWS Terrain Tiles (Tilezen/Mapzen "terrarium" PNG
tiles, public, no account): USGS 3DEP (about 10 m) in the United States,
EU-DEM (25 m) in Europe, SRTM and GMTED2010 elsewhere. Heights in the tiles
are above the EGM96 geoid; the model works above the WGS84 ellipsoid, so the
geoid height of the site (N, smooth: it changes by less than a metre over a
strewn field) is added: h_ellipsoid = h_geoid + N.

A :class:`TerrainGrid` is a regular latitude-longitude grid of ellipsoidal
heights, bilinear between nodes and held constant beyond its edges. Both
solvers use it for the ground event.
"""

from dataclasses import dataclass
import io
import math
from pathlib import Path
import urllib.request

import numpy as np

TERRAIN_TILES_URL = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"
"""AWS Terrain Tiles, terrarium encoding (https://github.com/tilezen/joerd/blob/master/docs/formats.md)."""

TERRAIN_ATTRIBUTION = (
    "Terrain: AWS Terrain Tiles (Tilezen Joerd). ArcticDEM terrain data DEM(s) were created from DigitalGlobe, "
    "Inc., imagery and funded under National Science Foundation awards 1043681, 1559691, and 1542736; Australia "
    "terrain data (c) Commonwealth of Australia (Geoscience Australia) 2017; Austria terrain data (c) offene Daten "
    "Oesterreichs - Digitales Gelaendemodell (DGM) Oesterreich; Canada terrain data contains information licensed "
    "under the Open Government Licence - Canada; Europe terrain data produced using Copernicus data and information "
    "funded by the European Union - EU-DEM layers; Global ETOPO1 terrain data U.S. National Oceanic and Atmospheric "
    "Administration; Mexico terrain data source: INEGI, Continental relief, 2016; New Zealand terrain data Copyright "
    "2011 Crown copyright (c) Land Information New Zealand and the New Zealand Government (All rights reserved); "
    "Norway terrain data (c) Kartverket; United Kingdom terrain data (c) Environment Agency copyright and/or database "
    "right 2015. All rights reserved; United States 3DEP (formerly NED) and global GMTED2010 and SRTM terrain data "
    "courtesy of the U.S. Geological Survey."
)
"""Attribution required by the terrain data providers (https://github.com/tilezen/joerd/blob/master/docs/attribution.md)."""

TILE_SIZE = 256
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "meteorfall" / "terrain"


@dataclass(frozen=True)
class TerrainGrid:
    """Ground height on a regular latitude-longitude grid.

    Attributes:
        lat_deg (np.ndarray): Latitudes [deg], ascending, uniform.
        lon_deg (np.ndarray): Longitudes [deg], ascending, uniform (no wrap at 180 deg).
        height_m (np.ndarray): Height above the WGS84 ellipsoid [m], shape (n_lat, n_lon).
        geoid_height_m (float): Geoid height N added to the source heights [m].
        source (str): Where the heights came from.
        attribution (str): Attribution required by the data providers.
    """

    lat_deg: np.ndarray
    lon_deg: np.ndarray
    height_m: np.ndarray
    geoid_height_m: float = 0.0
    source: str = ""
    attribution: str = ""

    def __post_init__(self) -> None:
        for name in ("lat_deg", "lon_deg"):
            values = np.asarray(getattr(self, name), dtype=float)
            steps = np.diff(values)
            if values.ndim != 1 or values.size < 2 or np.any(steps <= 0.0) or not np.allclose(steps, steps[0]):
                raise ValueError(f"{name} must be uniform and strictly ascending with at least two values")
            object.__setattr__(self, name, values)
        heights = np.asarray(self.height_m, dtype=float)
        if heights.shape != (self.lat_deg.size, self.lon_deg.size):
            raise ValueError(f"height_m has shape {heights.shape}, expected {(self.lat_deg.size, self.lon_deg.size)}")
        object.__setattr__(self, "height_m", heights)

    @property
    def grid_parameters(self) -> tuple[float, float, float, float]:
        """(first latitude, latitude step, first longitude, longitude step) [deg], for the compiled integrator."""
        return (
            float(self.lat_deg[0]),
            float(self.lat_deg[1] - self.lat_deg[0]),
            float(self.lon_deg[0]),
            float(self.lon_deg[1] - self.lon_deg[0]),
        )

    def height_at(self, lat_deg: float, lon_deg: float) -> float:
        """Ground height above the ellipsoid [m], bilinear; constant beyond the edges of the grid."""
        lat0, dlat, lon0, dlon = self.grid_parameters
        return terrain_height(lat_deg, lon_deg, lat0, dlat, lon0, dlon, self.height_m)

    def heights_at(self, lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
        """Vectorised :meth:`height_at` [m above the ellipsoid]."""
        from scipy.interpolate import RegularGridInterpolator

        lat = np.clip(np.asarray(lat_deg, dtype=float), self.lat_deg[0], self.lat_deg[-1])
        lon = np.clip(np.asarray(lon_deg, dtype=float), self.lon_deg[0], self.lon_deg[-1])
        interpolator = RegularGridInterpolator((self.lat_deg, self.lon_deg), self.height_m)
        return interpolator(np.stack([lat.ravel(), lon.ravel()], axis=-1)).reshape(lat.shape)

    def save(self, path: Path) -> None:
        """Save as a compressed ``.npz`` file (heights as float32, no pickled objects)."""
        np.savez_compressed(
            path,
            lat_deg=self.lat_deg,
            lon_deg=self.lon_deg,
            height_m=self.height_m.astype(np.float32),
            geoid_height_m=np.array(self.geoid_height_m),
            source=np.array(self.source),
            attribution=np.array(self.attribution),
        )

    @classmethod
    def load(cls, path: Path) -> "TerrainGrid":
        """Load a grid saved with :meth:`save`."""
        with np.load(path) as data:
            return cls(
                lat_deg=data["lat_deg"],
                lon_deg=data["lon_deg"],
                height_m=data["height_m"],
                geoid_height_m=float(data["geoid_height_m"]),
                source=str(data["source"]),
                attribution=str(data["attribution"]),
            )


def terrain_height(lat_deg, lon_deg, lat0, dlat, lon0, dlon, heights) -> float:
    """Bilinear height on a uniform grid, clamped at the edges (same as the compiled version)."""
    n_lat, n_lon = heights.shape
    s = min(max((lat_deg - lat0) / dlat, 0.0), n_lat - 1.0)
    u = min(max((lon_deg - lon0) / dlon, 0.0), n_lon - 1.0)
    i = min(int(s), n_lat - 2)
    j = min(int(u), n_lon - 2)
    a = s - i
    b = u - j
    return float(
        (1 - a) * (1 - b) * heights[i, j]
        + (1 - a) * b * heights[i, j + 1]
        + a * (1 - b) * heights[i + 1, j]
        + a * b * heights[i + 1, j + 1]
    )


GEOID_EVAL_URL = "https://geographiclib.sourceforge.io/cgi-bin/GeoidEval?input={lat:.5f}+{lon:.5f}"
"""GeographicLib's online geoid calculator (EGM84, EGM96, EGM2008)."""


def geoid_height_egm96(lat_deg: float, lon_deg: float) -> float:
    """EGM96 geoid height N at a site [m], from GeographicLib's GeoidEval web service.

    Only the site coordinates are sent. N changes by less than a metre over a
    strewn field, so one value per fall is enough.

    Args:
        lat_deg (float): Latitude [deg].
        lon_deg (float): Longitude [deg].

    Returns:
        float: N [m] (height of the geoid above the WGS84 ellipsoid).
    """
    import re

    request = urllib.request.Request(GEOID_EVAL_URL.format(lat=lat_deg, lon=lon_deg), headers={"User-Agent": "meteorfall"})
    with urllib.request.urlopen(request, timeout=60) as response:
        text = response.read().decode("utf-8", errors="replace")
    match = re.search(r"EGM96\s*=\s*([-+]?\d+(?:\.\d+)?)", re.sub(r"<[^>]+>", " ", text))
    if match is None:
        raise RuntimeError("GeoidEval did not return an EGM96 value")
    return float(match.group(1))


def decode_terrarium(rgb: np.ndarray) -> np.ndarray:
    """Heights [m] from a terrarium-encoded RGB image: R * 256 + G + B / 256 - 32768."""
    rgb = np.asarray(rgb, dtype=float)
    return rgb[..., 0] * 256.0 + rgb[..., 1] + rgb[..., 2] / 256.0 - 32768.0


def _tile_coordinates(lat_deg: np.ndarray, lon_deg: np.ndarray, zoom: int) -> tuple[np.ndarray, np.ndarray]:
    """Continuous Web Mercator tile coordinates (x, y) of points at a zoom level."""
    n = 2.0**zoom
    x = (np.asarray(lon_deg) + 180.0) / 360.0 * n
    lat = np.radians(np.asarray(lat_deg))
    y = (1.0 - np.arcsinh(np.tan(lat)) / math.pi) / 2.0 * n
    return x, y


def _tile(zoom: int, x: int, y: int, cache_dir: Path) -> np.ndarray:
    """Heights of one terrarium tile [m above the geoid], cached as the original PNG."""
    from PIL import Image

    path = cache_dir / str(zoom) / str(x) / f"{y}.png"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(TERRAIN_TILES_URL.format(z=zoom, x=x, y=y), headers={"User-Agent": "meteorfall"})
        with urllib.request.urlopen(request, timeout=60) as response:
            path.write_bytes(response.read())
    with Image.open(io.BytesIO(path.read_bytes())) as image:
        return decode_terrarium(np.asarray(image.convert("RGB")))


def fetch_terrain(
    lat_range_deg: tuple[float, float],
    lon_range_deg: tuple[float, float],
    geoid_height_m: float,
    spacing_deg: float = 0.001,
    zoom: int = 12,
    cache_dir: Path = DEFAULT_CACHE_DIR,
) -> TerrainGrid:
    """Ground heights over a box from the AWS Terrain Tiles.

    Args:
        lat_range_deg (tuple[float, float]): Southern and northern edges [deg].
        lon_range_deg (tuple[float, float]): Western and eastern edges [deg].
        geoid_height_m (float): EGM96 geoid height of the site, N [m] (the tiles
            are above the geoid; the grid is above the ellipsoid).
        spacing_deg (float): Grid spacing [deg] (0.001 deg is about 100 m).
        zoom (int): Tile zoom level (12: about 28 m pixels at 45 deg latitude).
        cache_dir (Path): Where downloaded tiles are kept.

    Returns:
        TerrainGrid: Heights above the WGS84 ellipsoid.
    """
    from scipy.ndimage import map_coordinates

    lat = np.arange(lat_range_deg[0], lat_range_deg[1] + spacing_deg / 2, spacing_deg)
    lon = np.arange(lon_range_deg[0], lon_range_deg[1] + spacing_deg / 2, spacing_deg)
    x_edges, y_edges = _tile_coordinates(np.array(lat_range_deg), np.array(lon_range_deg), zoom)
    x0, x1 = int(np.floor(x_edges.min())), int(np.floor(x_edges.max()))
    y0, y1 = int(np.floor(y_edges.min())), int(np.floor(y_edges.max()))
    mosaic = np.vstack(
        [np.hstack([_tile(zoom, x, y, cache_dir) for x in range(x0, x1 + 1)]) for y in range(y0, y1 + 1)]
    )
    lat_grid, lon_grid = np.meshgrid(lat, lon, indexing="ij")
    x, y = _tile_coordinates(lat_grid, lon_grid, zoom)
    rows = (y - y0) * TILE_SIZE - 0.5  # pixel centres sit at half-integer tile coordinates
    columns = (x - x0) * TILE_SIZE - 0.5
    heights = map_coordinates(mosaic, [rows, columns], order=1, mode="nearest")
    return TerrainGrid(
        lat_deg=lat,
        lon_deg=lon,
        height_m=heights + geoid_height_m,
        geoid_height_m=geoid_height_m,
        source=f"AWS Terrain Tiles (terrarium), zoom {zoom}, {(x1 - x0 + 1) * (y1 - y0 + 1)} tiles; "
        f"EGM96 geoid height {geoid_height_m:+.2f} m added",
        attribution=TERRAIN_ATTRIBUTION,
    )
