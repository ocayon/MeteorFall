"""Screening of large fireballs for possible meteorite falls.

The source is the CNEOS fireball database of NASA/JPL (``ssd-api.jpl.nasa.gov/fireball.api``): fireballs
detected by US government sensors, worldwide, a few tens a year, energetic enough (decimetre to metre-sized
bodies) to drop meteorites when they are slow and penetrate deep. Each record gives the time, the location and
height of peak brightness, the radiated and the estimated impact energy, and for about half of the events the
velocity before entry (Earth-fixed). No errors are given.

Camera networks such as the Global Meteor Network catch fainter fireballs with precise trajectories, but their
public trajectory summaries seem to lack the meteorite droppers (issue #21); a CNEOS candidate over a camera
network is the case to look for its trajectory there (``scripts/import_wmpl.py``).

:func:`screen` flags each fireball; a **candidate** is located, has a velocity, peaked low and slowly, and lies
(at least partly) over land. :meth:`CneosFireball.observation` turns one into a rough trajectory, and
:func:`case_config` into a ``case.json`` with wide priors (``scripts/screen_fireballs.py --cases``).
"""

from dataclasses import dataclass
from datetime import datetime
import json
import math
import urllib.parse
import urllib.request

import numpy as np

from .cases import FallObservation
from .geodesy import ecef_to_enu_vector, ecef_to_lla, lla_to_ecef

CNEOS_API = "https://ssd-api.jpl.nasa.gov/fireball.api"
CNEOS_SOURCE = "CNEOS fireball database, NASA/JPL (https://cneos.jpl.nasa.gov/fireballs/, API ssd-api.jpl.nasa.gov/fireball.api)"
KILOTON_J = 4.184e12
"""Energy of one kiloton of TNT [J]."""

LOW_PEAK_HEIGHT_M = 40.0e3
"""Peak brightness at or below this height counts as deep (Košice 37.0 km, Novo Mesto 34.5 km in CNEOS)."""

SLOW_SPEED_M_S = 25.0e3
"""Entry speeds at or below this count as slow enough to drop meteorites (Novo Mesto 21.5 km/s in CNEOS)."""

RADIANT_SIGMA_DEG = 3.0
"""Assumed one-sigma error of a CNEOS radiant [deg]: Košice's and Novo Mesto's differ from their camera
trajectories by 3.8 and 0.8 deg (docs/screening.md); other events may be worse."""

SPEED_SIGMA_M_S = 1000.0
"""Assumed one-sigma error of a CNEOS speed [m/s] (Košice and Novo Mesto: 0.1 and 0.6 km/s off)."""

CNEOS_MASS_RANGE = (0.05, 2.0)
"""Range of the entry mass in a candidate's Monte Carlo, as factors on the CNEOS mass (log-uniform).

Five falls with an independent mass (docs/screening.md) lie at 0.17 to 1.25 times the CNEOS mass: below about
1 kt (Novo Mesto, Košice, 2018 LA) CNEOS gives 4.5 to 6 times the independent mass, above (Ozerki, Chelyabinsk)
about the same. Five are too few for a correction; the range covers them all, with a margin."""


@dataclass(frozen=True)
class CneosFireball:
    """One record of the CNEOS fireball database.

    Attributes:
        time_utc (datetime): Time of peak brightness (UTC).
        lat_deg (float): Latitude of peak brightness [deg] (NaN if not given).
        lon_deg (float): Longitude of peak brightness [deg] (NaN if not given).
        height_m (float): Height of peak brightness [m] (NaN if not given).
        velocity_ecef_m_s (np.ndarray | None): Velocity before entry, Earth-fixed axes [m/s], if given.
        radiated_energy_j (float): Total radiated energy [J].
        impact_energy_kt (float): Estimated total impact energy [kt TNT].
    """

    time_utc: datetime
    lat_deg: float
    lon_deg: float
    height_m: float
    velocity_ecef_m_s: np.ndarray | None
    radiated_energy_j: float
    impact_energy_kt: float

    @property
    def located(self) -> bool:
        """The location and height of peak brightness are given."""
        return all(math.isfinite(v) for v in (self.lat_deg, self.lon_deg, self.height_m))

    @property
    def speed_m_s(self) -> float:
        """Speed before entry [m/s] (NaN if not given)."""
        return math.nan if self.velocity_ecef_m_s is None else float(np.linalg.norm(self.velocity_ecef_m_s))

    @property
    def mass_kg(self) -> float:
        """Mass from the impact energy and the speed, m = 2 E / v^2 [kg] (NaN without a speed).

        CNEOS's impact energy comes from the radiated energy through an empirical efficiency. For falls below
        about 1 kt this mass is 4.5 to 6 times the independent estimates (:data:`CNEOS_MASS_RANGE`).
        """
        return 2.0 * self.impact_energy_kt * KILOTON_J / self.speed_m_s**2

    @property
    def radiant(self) -> tuple[float, float]:
        """Azimuth (from north, east positive) and elevation [deg] of the radiant at the peak (NaN if unknown)."""
        if self.velocity_ecef_m_s is None or not self.located:
            return math.nan, math.nan
        east, north, up = ecef_to_enu_vector(-self.velocity_ecef_m_s / self.speed_m_s, self.lat_deg, self.lon_deg)
        return math.degrees(math.atan2(east, north)) % 360.0, math.degrees(math.asin(up))

    @property
    def label(self) -> str:
        """Short name, e.g. "cneos_20200228_093034"."""
        return f"cneos_{self.time_utc:%Y%m%d_%H%M%S}"

    def observation(self, start_height_m: float = 100.0e3) -> FallObservation:
        """A straight trajectory through the point of peak brightness, along the CNEOS velocity.

        The trajectory starts where the line back along the velocity reaches ``start_height_m`` and "ends" at the
        peak: CNEOS gives no end of the luminous flight. The epoch is the time of peak brightness. Only the
        direction, the speed and the point matter for a strewn field started from the top.

        Args:
            start_height_m (float): Height of the first point [m].

        Returns:
            FallObservation: The trajectory (flat ground at 0 m).
        """
        if self.velocity_ecef_m_s is None or not self.located:
            raise ValueError(f"{self.label}: no velocity or location in CNEOS")
        peak = lla_to_ecef(self.lat_deg, self.lon_deg, self.height_m)
        backward = -self.velocity_ecef_m_s / self.speed_m_s
        low, high = 0.0, 10.0 * start_height_m  # distance back along the track to start_height_m (bisection)
        for _ in range(60):
            middle = 0.5 * (low + high)
            if ecef_to_lla(*(peak + middle * backward))[2] < start_height_m:
                low = middle
            else:
                high = middle
        start_lat, start_lon, start_height = ecef_to_lla(*(peak + low * backward))
        return FallObservation(
            name=self.label,
            epoch_utc=self.time_utc,
            start_lat_deg=start_lat,
            start_lon_deg=start_lon,
            start_height_m=start_height,
            end_lat_deg=self.lat_deg,
            end_lon_deg=self.lon_deg,
            end_height_m=self.height_m,
            entry_speed_m_s=self.speed_m_s,
            ground_height_m=0.0,
        )


def _number(value) -> float:
    return math.nan if value is None else float(value)


def parse_cneos(payload: dict) -> list[CneosFireball]:
    """Records of a CNEOS fireball API response (version 1.x), in the order given (newest first).

    Args:
        payload (dict): Decoded JSON: ``fields`` and ``data``.

    Returns:
        list[CneosFireball]: One per record.
    """
    fireballs = []
    for values in payload.get("data", []):
        row = dict(zip(payload["fields"], values, strict=True))
        lat, lon = _number(row.get("lat")), _number(row.get("lon"))
        if row.get("lat-dir") == "S":
            lat = -lat
        if row.get("lon-dir") == "W":
            lon = -lon
        velocity = None
        if all(row.get(key) is not None for key in ("vx", "vy", "vz")):
            velocity = 1e3 * np.array([float(row["vx"]), float(row["vy"]), float(row["vz"])])
        fireballs.append(
            CneosFireball(
                time_utc=datetime.strptime(row["date"], "%Y-%m-%d %H:%M:%S"),
                lat_deg=lat,
                lon_deg=lon,
                height_m=1e3 * _number(row.get("alt")),
                velocity_ecef_m_s=velocity,
                radiated_energy_j=1e10 * _number(row.get("energy")),
                impact_energy_kt=_number(row.get("impact-e")),
            )
        )
    return fireballs


def fetch_cneos(date_min: str, date_max: str, timeout_s: float = 60.0) -> list[CneosFireball]:
    """Fireballs of the CNEOS database between two dates (inclusive), from the JPL API.

    Args:
        date_min (str): First date, "YYYY-MM-DD" (or with a time).
        date_max (str): Last date.
        timeout_s (float): Network timeout [s].

    Returns:
        list[CneosFireball]: Newest first.
    """
    query = urllib.parse.urlencode({"date-min": date_min, "date-max": date_max, "req-loc": "false", "vel-comp": "true"})
    request = urllib.request.Request(f"{CNEOS_API}?{query}", headers={"User-Agent": "meteorfall"})
    with urllib.request.urlopen(request, timeout=timeout_s) as response:
        return parse_cneos(json.load(response))


def land_fraction(lat_deg: float, lon_deg: float, radius_deg: float = 0.5) -> float:
    """Fraction of a box around a point that is land, from the AWS Terrain Tiles (zoom 5, about 5 km pixels).

    The tiles hold bathymetry, so a height above the geoid marks land (land below sea level counts as sea). The box
    is moved inside 84 deg of latitude and away from the antimeridian.

    Args:
        lat_deg (float): Latitude [deg].
        lon_deg (float): Longitude [deg].
        radius_deg (float): Half-width of the box [deg] (0.5 deg: about the uncertainty of a CNEOS location).

    Returns:
        float: Between 0 (all sea) and 1 (all land).
    """
    from .terrain import fetch_terrain

    lat_deg = min(max(lat_deg, -84.0 + radius_deg), 84.0 - radius_deg)  # the tiles stop at 85 deg (Web Mercator)
    lon_deg = min(max(lon_deg, -179.99 + radius_deg), 179.99 - radius_deg)  # no box across the antimeridian
    south, north = lat_deg - radius_deg, lat_deg + radius_deg
    west, east = lon_deg - radius_deg, lon_deg + radius_deg
    grid = fetch_terrain((south, north), (west, east), 0.0, spacing_deg=0.05, zoom=5)
    return float(np.mean(grid.height_m > 0.0))


@dataclass(frozen=True)
class Screening:
    """Flags of one fireball.

    Attributes:
        fireball (CneosFireball): The record.
        located (bool): Location and height of peak brightness given.
        has_velocity (bool): Velocity given.
        low (bool): Peak brightness at or below :data:`LOW_PEAK_HEIGHT_M`.
        slow (bool): Entry speed at or below :data:`SLOW_SPEED_M_S`.
        land (float): Fraction of land around the peak point (NaN if not checked).
    """

    fireball: CneosFireball
    located: bool
    has_velocity: bool
    low: bool
    slow: bool
    land: float = math.nan

    @property
    def candidate(self) -> bool:
        """Possible meteorite fall worth a strewn field: located, with a velocity, low, slow and over land."""
        return self.located and self.has_velocity and self.low and self.slow and self.land > 0.0

    @property
    def reasons(self) -> str:
        """Why it is not a candidate, or "candidate"."""
        if self.candidate:
            return "candidate"
        missing = []
        if not self.located:
            missing.append("no location")
        elif not self.low:
            missing.append("peak high")
        if not self.has_velocity:
            missing.append("no velocity")
        elif not self.slow:
            missing.append("fast")
        if self.located and self.low and self.slow and not self.land > 0.0:
            missing.append("over sea" if math.isfinite(self.land) else "land not checked")
        return ", ".join(missing)


def screen(fireball: CneosFireball, check_land: bool = True) -> Screening:
    """Flag a fireball; the land is checked (one terrain tile fetch) only for low, slow, located ones.

    Args:
        fireball (CneosFireball): The record.
        check_land (bool): Look up the land fraction around the peak point (needs the network).

    Returns:
        Screening: The flags.
    """
    located = fireball.located
    has_velocity = fireball.velocity_ecef_m_s is not None
    low = located and fireball.height_m <= LOW_PEAK_HEIGHT_M
    slow = has_velocity and fireball.speed_m_s <= SLOW_SPEED_M_S
    land = math.nan
    if check_land and located and low and slow:
        land = land_fraction(fireball.lat_deg, fireball.lon_deg)
    return Screening(fireball, located, has_velocity, low, slow, land)


def case_config(fireball: CneosFireball) -> dict:
    """A ``case.json`` for a fireball from its CNEOS record alone, with wide priors.

    The trajectory is the straight line along the CNEOS velocity through the point of peak brightness (CNEOS
    gives no end of the luminous flight), with assumed errors (:data:`RADIANT_SIGMA_DEG`, :data:`SPEED_SIGMA_M_S`).
    The meteoroid is a generic stony one with the thesis cascade, its mass from the impact energy, and the Monte
    Carlo varies the mass over :data:`CNEOS_MASS_RANGE` and the strength from 0.1 to 10 times the default
    (docs/wide_priors.md).

    Args:
        fireball (CneosFireball): A located record with a velocity.

    Returns:
        dict: The case, ready for ``data/<fireball.label>/case.json``.
    """
    observation = fireball.observation()
    azimuth, elevation = fireball.radiant
    return {
        "title": f"CNEOS fireball {fireball.time_utc:%Y-%m-%d %H:%M} UTC ({fireball.lat_deg:.1f}, {fireball.lon_deg:.1f})",
        "description": "Candidate of the fireball screen (scripts/screen_fireballs.py), from its CNEOS record alone: "
        "a straight trajectory along the CNEOS velocity through the point of peak brightness, and a meteoroid with "
        "wide priors (docs/wide_priors.md).",
        "references": [CNEOS_SOURCE],
        "observation": {
            "source": f"{CNEOS_SOURCE}: time, location and height of peak brightness, pre-entry velocity (Earth-fixed). "
            "The start is where the line back along the velocity reaches 100 km; the end is the peak point, not the "
            "end of the luminous flight (CNEOS does not give it). CNEOS does not state the datum of its heights; they "
            "are used as above the ellipsoid.",
            "epoch_utc": fireball.time_utc.isoformat(),
            "start": {"lat_deg": round(observation.start_lat_deg, 6), "lon_deg": round(observation.start_lon_deg, 6),
                      "height_m": round(observation.start_height_m, 1)},  # fmt: skip
            "end": {"lat_deg": fireball.lat_deg, "lon_deg": fireball.lon_deg, "height_m": fireball.height_m},
            "entry_speed_m_s": round(fireball.speed_m_s, 1),
            "radiant": {"source": "from the CNEOS velocity, at the peak point", "azimuth_deg": round(azimuth, 3),
                        "elevation_deg": round(elevation, 3), "at": "end"},  # fmt: skip
            "ground_height_m": 0.0,
            "ground_height_note": "Flat ground only where there is no terrain; the terrain grid replaces it.",
        },
        "trajectory_uncertainty": {
            "source": "assumed: CNEOS gives no errors (docs/screening.md)",
            "slope_deg": RADIANT_SIGMA_DEG,
            "azimuth_deg": RADIANT_SIGMA_DEG,
            "speed_m_s": SPEED_SIGMA_M_S,
        },
        "meteoroid": {
            "wide": {
                "source": f"mass from the CNEOS impact energy ({fireball.impact_energy_kt:g} kt) and speed, "
                "m = 2E/v^2: for falls below about 1 kt 4.5 to 6 times the independent estimates "
                "(docs/screening.md); generic stony meteoroid, sphere drag, the thesis cascade",
                "mass_kg": round(fireball.mass_kg, 1),
            }
        },
        "monte_carlo": {
            "source": f"wide priors (docs/wide_priors.md): entry mass {CNEOS_MASS_RANGE[0]:g} to "
            f"{CNEOS_MASS_RANGE[1]:g} times the CNEOS mass (the range of five falls with independent masses, "
            "docs/screening.md), strength 0.1-10 times the default, both log-uniform; fragment shapes",
            "mass_factor": list(CNEOS_MASS_RANGE),
            "strength_factor": [0.1, 10.0],
            "fragment_drag_factor_sphere": [1.0, 2.0],
        },
        "wind": {"times_utc": [fireball.time_utc.isoformat()]},
    }
