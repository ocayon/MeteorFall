"""Meteorite falls as data: one folder per fall, read with :func:`load_case`.

Each fall has a folder ``data/<name>/`` with a ``case.json`` and the files it
names. Adding a fall means adding a folder; no code changes. The
``case.json`` holds:

* ``observation``: epoch, start and end of the luminous trajectory, entry
  speed, flat ground height (fallback when there is no terrain);
* ``trajectory_uncertainty``: one-sigma radiant elevation, azimuth and speed;
* ``reference_orbit`` (optional): published elements with one-sigma, for checks;
* ``meteoroid`` (optional): named variants of the meteoroid properties, each
  with optional fragmentation ``events`` (anchored at heights, or at dynamic
  pressures);
* ``monte_carlo`` (optional): ranges of the inputs drawn for each run,
  including ``wind_error`` (default :data:`DEFAULT_WIND_ERROR`; ``null`` turns
  it off);
* ``dark_flight_release`` (optional): a published release point for
  dark-flight-only tests;
* ``wind``: the times of the wind scenarios, and optionally a radiosonde-format
  ``sounding`` file;
* ``recoveries``: CSV file of the finds (date, lat_deg, lon_deg, mass_g, note).

Other files are found by name: ``era5_wind_subset*.npz`` and
``era5_surface*.npz`` (ERA5, matched by their hours), ``gfs_wind_subset*.npz``
(GFS), ``terrain.npz`` (:class:`~meteorfall.terrain.TerrainGrid`). Every value
records its source in the file.
"""

from dataclasses import dataclass, replace
from datetime import datetime
from functools import cached_property
import json
import math
from pathlib import Path
from typing import TYPE_CHECKING
import warnings

import numpy as np

from .cases import DATA_DIR, DarkFlightRelease, FallObservation, MeteoroidProperties, TrajectoryUncertainty, load_recoveries
from .dynamics import sphere_shape_density_coefficient
from .fragmentation import FragmentationEvent

if TYPE_CHECKING:
    from .cases import RecoveredMeteorite
    from .materials import MaterialClass
    from .simulation import FallUncertainty
    from .release import ReleasePoint, ReleaseUncertainty, StoneModel
    from .terrain import TerrainGrid
    from .wind import WindError, WindProfile

RESULTS_DIR = DATA_DIR.parent / "results"
"""Results of each fall go to ``results/<name>/`` (not under version control)."""


def list_cases() -> list[str]:
    """Names of the falls with a ``case.json`` under ``data/``."""
    return sorted(path.parent.name for path in DATA_DIR.glob("*/case.json"))


def load_case(name: str) -> "Case":
    """The fall ``data/<name>/case.json``.

    Args:
        name (str): Folder name, e.g. "hamburg_2018".

    Returns:
        Case: The fall.
    """
    path = DATA_DIR / name / "case.json"
    if not path.exists():
        raise FileNotFoundError(f"no case {name!r}; available: {', '.join(list_cases())}")
    return Case(name=name, config=json.loads(path.read_text(encoding="utf-8")))


def _epoch(text: str) -> datetime:
    return datetime.fromisoformat(text)


def _event(entry: dict) -> FragmentationEvent:
    return FragmentationEvent(
        dynamic_pressure_pa=float(entry.get("dynamic_pressure_pa", math.inf)),
        dust_fraction=tuple(entry["dust_fraction"]),
        fragment_fraction=tuple(entry["fragment_fraction"]),
        n_fragments=int(entry["n_fragments"]),
        mass_index=float(entry.get("mass_index", 1.0)),
        terminal=bool(entry.get("terminal", False)),
        height_m=entry.get("height_m"),
        eroding_fraction=tuple(entry.get("eroding_fraction", (0.0, 0.0))),
        n_eroding=int(entry.get("n_eroding", 1)),
        erosion_coefficient=float(entry.get("erosion_coefficient", 0.0)),
        eroding_ablation_coefficient=entry.get("eroding_ablation_coefficient"),
    )


GENERIC_DEFAULTS = {"bulk_density_kg_m3": 3400.0, "ablation_coefficient": 4.0e-9, "strength_pa": 1.0e6}
"""Used when neither case.json nor the class catalogue gives a value (stony meteoroid)."""


DEFAULT_WIND_ERROR = {
    "speed_factor": [0.85, 1.15],
    "offset_m_s": [-2.0, 2.0],
    "source": (
        "Assumed (docs/wind.md#wind-error), one draw per run for the whole profile: wind speed x 0.85-1.15 as "
        "Moscati et al. (2026) on GFS, plus an east and a north offset of -2 to +2 m/s each, the size DFN_darkflight "
        "draws per layer. Not fitted to the finds."
    ),
}
"""Wind error drawn for each run when ``monte_carlo.wind_error`` is not in case.json (issue #4)."""


def _sphere_k(density: float) -> float:
    """K of a sphere: Ceplecha's Gamma(4) = 0.58 times the sphere's shape factor 1.209, times density^(-2/3)."""
    return sphere_shape_density_coefficient(density)


@dataclass(frozen=True)
class Case:
    """One meteorite fall: observation, meteoroid, winds, terrain and finds.

    Attributes:
        name (str): Folder name under ``data/``.
        config (dict): Contents of ``case.json``.
    """

    name: str
    config: dict

    @property
    def title(self) -> str:
        """Human-readable name of the fall."""
        return self.config.get("title", self.name)

    @property
    def data_dir(self) -> Path:
        """``data/<name>/``."""
        return DATA_DIR / self.name

    @property
    def results_dir(self) -> Path:
        """``results/<name>/``, created on first use."""
        path = RESULTS_DIR / self.name
        path.mkdir(parents=True, exist_ok=True)
        return path

    @cached_property
    def observation(self) -> FallObservation:
        """Observed luminous trajectory, on the published radiant if ``observation.radiant`` is given.

        The radiant is either the apparent J2000 right ascension and declination (``apparent_ra_deg``,
        ``apparent_dec_deg``) or the apparent ground-fixed azimuth and elevation at the start or end point
        (``azimuth_deg``, ``elevation_deg``, ``at``), as in WMPL's reports.
        """
        entry = self.config["observation"]
        observation = FallObservation(
            name=self.title,
            epoch_utc=_epoch(entry["epoch_utc"]),
            start_lat_deg=entry["start"]["lat_deg"],
            start_lon_deg=entry["start"]["lon_deg"],
            start_height_m=entry["start"]["height_m"],
            end_lat_deg=entry["end"]["lat_deg"],
            end_lon_deg=entry["end"]["lon_deg"],
            end_height_m=entry["end"]["height_m"],
            entry_speed_m_s=entry["entry_speed_m_s"],
            ground_height_m=entry.get("ground_height_m", 0.0),
        )
        radiant = entry.get("radiant")
        if radiant is not None and "apparent_ra_deg" in radiant:
            observation = observation.with_apparent_radiant(radiant["apparent_ra_deg"], radiant["apparent_dec_deg"])
        elif radiant is not None:
            observation = observation.with_radiant_azimuth_elevation(
                radiant["azimuth_deg"], radiant["elevation_deg"], radiant.get("at", "start")
            )
        return observation

    @property
    def trajectory_uncertainty(self) -> TrajectoryUncertainty | None:
        """One-sigma radiant and speed errors, if given."""
        entry = self.config.get("trajectory_uncertainty")
        if entry is None:
            return None
        return TrajectoryUncertainty(entry["slope_deg"], entry["azimuth_deg"], entry["speed_m_s"])

    @property
    def reference_orbit(self) -> dict[str, tuple[float, float]] | None:
        """Published orbit: value and one-sigma by element name, if given."""
        entry = self.config.get("reference_orbit")
        if entry is None:
            return None
        return {key: (float(v[0]), float(v[1])) for key, v in entry.items() if key != "source"}

    @property
    def meteoroid_variants(self) -> list[str]:
        """Names of the meteoroid variants (e.g. "calibrated", "thesis")."""
        return list(self.config.get("meteoroid", {}))

    def meteoroid(self, variant: str | None = None) -> MeteoroidProperties:
        """Meteoroid properties of a variant (default: the first one listed).

        Args:
            variant (str | None): Name of the variant.

        Returns:
            MeteoroidProperties: The properties, with their fragmentation events.
        """
        variants = self.config.get("meteoroid")
        if not variants:
            raise ValueError(f"case {self.name!r} has no meteoroid model")
        entry = variants[variant or next(iter(variants))]
        density = self._value(entry, "bulk_density_kg_m3")
        return MeteoroidProperties(
            mass_kg=entry["mass_kg"],
            shape_density_coefficient=float(entry.get("shape_density_coefficient", _sphere_k(density))),
            ablation_coefficient=self._value(entry, "ablation_coefficient"),
            bulk_density_kg_m3=density,
            strength_pa=self._value(entry, "strength_pa"),
            strength_scaling_exponent=float(entry.get("strength_scaling_exponent", 0.25)),
            events=tuple(_event(e) for e in entry.get("events", ())),
        )

    @property
    def material(self) -> dict:
        """Meteorite class, density, exposure age and their source (empty if not given)."""
        return dict(self.config.get("material", {}))

    @property
    def material_class(self) -> "MaterialClass | None":
        """Catalogue entry of the meteorite class (data/materials.json), if the class is given and catalogued."""
        from .materials import material_class

        return material_class(self.material.get("class"))

    def _value(self, entry: dict, key: str) -> float:
        """A property from the case entry, else the class default, else the generic default (see ``defaults_used``)."""
        if key in entry:
            return float(entry[key])
        return self._default(key)[0]

    def _default(self, key: str) -> tuple[float, str]:
        material = self.material_class
        found = material.default(key) if material else None
        return found if found is not None else (GENERIC_DEFAULTS[key], "generic stony default")

    def defaults_used(self) -> list[tuple[str, float, str]]:
        """Properties not given in case.json and filled by default: (name, value, origin)."""
        entries = []
        variants = self.config.get("meteoroid") or {}
        if variants:
            entries.append(variants[next(iter(variants))])
        entries += [e.get("stones", {}) for e in self._release_entries()]
        # the single strength is used only by the thesis cascade; with events, the events set every breakup
        uses_strength = bool(variants) and not entries[0].get("events")
        keys = ["bulk_density_kg_m3", "ablation_coefficient"] + (["strength_pa"] if uses_strength else [])
        used = []
        for key in keys:
            if any(key not in e for e in entries):
                used.append((key, *self._default(key)))
        return used

    def _release_entries(self) -> list[dict]:
        entry = self.config.get("dark_flight_release")
        if entry is None:
            return []
        return list(entry) if isinstance(entry, list) else [entry]

    @property
    def dark_flight_release(self) -> DarkFlightRelease | None:
        """The (first) published release point of the dark flight, if given."""
        entries = self._release_entries()
        return self._release(entries[0]) if entries else None

    @property
    def release_points(self) -> list["ReleasePoint"]:
        """All published release points, with their stones and errors (``dark_flight_release`` may be a list)."""
        from .release import ReleasePoint

        return [
            ReleasePoint(self._release(e), self._stones(e), self._release_uncertainty(e), e.get("label", f"release {k + 1}"))
            for k, e in enumerate(self._release_entries())
        ]

    def _release(self, entry: dict) -> DarkFlightRelease:
        return DarkFlightRelease(
            name=f"{self.title}, dark-flight release",
            epoch_utc=_epoch(entry["epoch_utc"]),
            lat_deg=entry["lat_deg"],
            lon_deg=entry["lon_deg"],
            height_m=entry["height_m"],
            speed_m_s=entry["speed_m_s"],
            radiant_azimuth_deg=entry["radiant_azimuth_deg"],
            radiant_elevation_deg=entry["radiant_elevation_deg"],
            ground_height_m=entry["ground_height_m"],
        )

    @property
    def release_uncertainty(self) -> "ReleaseUncertainty":
        """One-sigma errors of the (first) dark-flight release point (zeros if not given)."""
        entries = self._release_entries()
        return self._release_uncertainty(entries[0] if entries else {})

    @property
    def stone_model(self) -> "StoneModel | None":
        """Stones released at the (first) dark-flight release point, if a release is given."""
        entries = self._release_entries()
        return self._stones(entries[0]) if entries else None

    def _release_uncertainty(self, release: dict) -> "ReleaseUncertainty":
        from .release import ReleaseUncertainty

        entry = release.get("uncertainty", {})
        return ReleaseUncertainty(**{k: float(v) for k, v in entry.items() if k != "source"})

    def _stones(self, release: dict) -> "StoneModel":
        from .release import StoneModel

        entry = release.get("stones", {})
        density = self._value(entry, "bulk_density_kg_m3")
        k = float(entry.get("shape_density_coefficient", _sphere_k(density)))
        drag_range = (1.0, 1.0)
        drag = self._fragment_drag()
        if drag is not None:
            (low, high), in_sphere_units = drag
            to_k = _sphere_k(density) / k if in_sphere_units else 1.0  # the stones' factor is on their own K
            drag_range = (low * to_k, high * to_k)
        return StoneModel(
            shape_density_coefficient=k,
            ablation_coefficient=self._value(entry, "ablation_coefficient"),
            bulk_density_kg_m3=density,
            mass_range_kg=tuple(entry.get("mass_range_kg", (0.001, 1.0))),
            stones_per_run=int(entry.get("stones_per_run", 40)),
            drag_factor_range=drag_range,
        )

    def _fragment_drag(self) -> tuple[tuple[float, float], bool] | None:
        """The fragment drag range of ``monte_carlo`` and whether it is in sphere units (None if not given).

        ``fragment_drag_factor_sphere`` is relative to a sphere's K at the density of the meteoroid or the stones
        (issue #43). The older ``fragment_drag_factor`` is relative to the K of the meteoroid variant (or of the
        stones), so it gives different shapes for falls with different K; it is still read, with a warning.
        """
        entry = self.config.get("monte_carlo", {})
        sphere, relative = _range(entry.get("fragment_drag_factor_sphere")), _range(entry.get("fragment_drag_factor"))
        if sphere is not None and relative is not None:
            raise ValueError(f"case {self.name!r}: give fragment_drag_factor_sphere or fragment_drag_factor, not both")
        if relative is not None:
            warnings.warn(
                f"case {self.name!r}: monte_carlo.fragment_drag_factor is relative to the case's K; "
                "use fragment_drag_factor_sphere (relative to a sphere, the same for every fall; issue #43)",
                UserWarning,
                stacklevel=3,
            )
            return relative, False
        return (sphere, True) if sphere is not None else None

    @cached_property
    def recoveries(self) -> list["RecoveredMeteorite"]:
        """Recovered meteorites."""
        return load_recoveries(self.data_dir / self.config["recoveries"])

    @cached_property
    def terrain(self) -> "TerrainGrid | None":
        """Terrain grid ``terrain.npz``, if present."""
        from .terrain import TerrainGrid

        path = self.data_dir / "terrain.npz"
        return TerrainGrid.load(path) if path.exists() else None

    @property
    def wind_times_utc(self) -> list[datetime]:
        """Times of the wind scenarios."""
        return [_epoch(t) for t in self.config.get("wind", {}).get("times_utc", [self.config["observation"]["epoch_utc"]])]

    def winds(self, source: str = "era5") -> tuple["WindProfile", ...]:
        """Wind profiles at the end of the luminous trajectory, one per wind time.

        The sources give heights above mean sea level. The profiles are raised by the geoid height N of the terrain
        grid, so that they are above the WGS84 ellipsoid like the rest of the model; without a terrain grid, N is
        not known and they are left as they are (issue #16).

        Args:
            source (str): "era5" (cached pressure-level and near-surface subsets,
                matched to each time by their hours), "gfs" (cached GFS subset), or
                "sounding" (the radiosonde-format file named in ``case.json``; one
                profile, used for every time).

        Returns:
            tuple[WindProfile, ...]: One profile per time.
        """
        geoid_m = self.terrain.geoid_height_m if self.terrain is not None else 0.0
        return tuple(profile.raised(geoid_m) for profile in self._winds_above_sea_level(source))

    def _winds_above_sea_level(self, source: str) -> tuple["WindProfile", ...]:
        from .era5 import Era5SurfaceSubset, Era5WindSubset, profile_from_era5
        from .wind import GfsWindSubset, profile_from_gfs, profile_from_sounding

        site = self.observation
        times = self.wind_times_utc
        if source == "sounding":
            profile = profile_from_sounding(self.data_dir / self.config["wind"]["sounding"], site.end_lat_deg, site.end_lon_deg)
            return tuple(profile for _ in times)
        if source == "gfs":
            path = next(iter(sorted(self.data_dir.glob("gfs_wind_subset*.npz"))), None)
            if path is None:
                raise FileNotFoundError(f"no GFS subset in {self.data_dir}")
            gfs = GfsWindSubset.load(path)
            day = times[0].replace(hour=0, minute=0, second=0, microsecond=0)
            return tuple(
                profile_from_gfs(replace(gfs, time_event_s=(t - day).total_seconds()), site.end_lat_deg, site.end_lon_deg)
                for t in times
            )
        if source != "era5":
            raise ValueError(f"unknown wind source {source!r}; use 'era5', 'gfs' or 'sounding'")
        levels = [Era5WindSubset.load(p) for p in sorted(self.data_dir.glob("era5_wind_subset*.npz"))]
        surfaces = [Era5SurfaceSubset.load(p) for p in sorted(self.data_dir.glob("era5_surface*.npz"))]
        if not levels:
            raise FileNotFoundError(f"no ERA5 subset in {self.data_dir}; fetch one with scripts/fetch_era5.py")
        profiles = []
        for t in times:
            stamp = np.datetime64(t, "us")
            level = next((s for s in levels if s.time_utc[0] <= stamp <= s.time_utc[1]), None)
            if level is None:
                raise ValueError(f"no ERA5 subset in {self.data_dir} covers {t:%Y-%m-%d %H:%M} UTC")
            surface = next((s for s in surfaces if np.array_equal(s.time_utc, level.time_utc)), None)
            profiles.append(profile_from_era5(level, site.end_lat_deg, site.end_lon_deg, epoch_utc=t, surface=surface))
        return tuple(profiles)

    @property
    def wind_error(self) -> "WindError | None":
        """Error of the wind drawn for each run: ``monte_carlo.wind_error``, else :data:`DEFAULT_WIND_ERROR`; None
        when case.json sets it to null."""
        from .wind import WindError

        entry = self.config.get("monte_carlo", {}).get("wind_error", DEFAULT_WIND_ERROR)
        if entry is None:
            return None
        return WindError(
            speed_factor=_range(entry.get("speed_factor")),
            direction_offset_deg=_range(entry.get("direction_offset_deg")),
            offset_m_s=_range(entry.get("offset_m_s")),
            source=entry.get("source", ""),
        )

    def fall_uncertainty(self, winds: tuple["WindProfile", ...], wind_error: bool = True) -> "FallUncertainty":
        """Inputs drawn for each Monte Carlo run: trajectory, wind scenario and error, event heights, fragment shapes.

        Args:
            winds (tuple[WindProfile, ...]): Wind scenarios.
            wind_error (bool): Draw the wind error (:attr:`wind_error`); False takes the winds as they are.
        """
        from .simulation import FallUncertainty

        entry = self.config.get("monte_carlo", {})
        drag = self._fragment_drag()
        return FallUncertainty(
            trajectory=self.trajectory_uncertainty,
            winds=tuple(winds),
            event_pressure_factor=_range(entry.get("event_pressure_factor")),
            event_height_offset_m=_range(entry.get("event_height_offset_m")),
            fragment_drag_factor=drag[0] if drag is not None and not drag[1] else None,
            fragment_drag_factor_sphere=drag[0] if drag is not None and drag[1] else None,
            mass_factor=_range(entry.get("mass_factor")),
            strength_factor=_range(entry.get("strength_factor")),
            wind_error=self.wind_error if wind_error else None,
        )


def _range(values) -> tuple[float, float] | None:
    return None if values is None else (float(values[0]), float(values[1]))


# Inputs: what a fall needs, and fetching what is missing ------------------------------

REQUIRED_INPUTS = {
    "title": "name of the fall",
    "observation": "epoch_utc, start and end of the luminous trajectory (lat_deg, lon_deg, height_m), entry_speed_m_s",
}
"""The minimum: with these alone the orbit and the source region can be computed."""

OPTIONAL_INPUTS = {
    "trajectory_uncertainty": "one-sigma radiant elevation, azimuth and speed: orbit and strewn-field uncertainty",
    "meteoroid": "mass, drag, ablation, density, strength, fragmentation events: the full flight and the strewn field",
    "dark_flight_release": "a published release point: the strewn field from the dark flight alone",
    "recoveries": "the finds: comparison of the strewn field with them",
    "reference_orbit": "a published orbit: comparison of the orbit",
    "material": "meteorite class, density, exposure age: the material section of the report",
    "monte_carlo": "ranges drawn for each run (event heights or pressures, fragment shapes relative to a sphere)",
    "wind": "times of the wind scenarios (default: the fall time); a radiosonde-format sounding",
}
"""Inputs that add to the analysis, and what each one adds."""

OBSERVATION_KEYS = ("epoch_utc", "start", "end", "entry_speed_m_s")


def check_inputs(case: "Case") -> list[str]:
    """Check a fall's ``case.json``.

    Raises:
        ValueError: If a required input is missing.

    Returns:
        list[str]: One line per optional input that is absent, saying what it would add.
    """
    missing = [key for key in REQUIRED_INPUTS if key not in case.config]
    missing += [f"observation.{key}" for key in OBSERVATION_KEYS if key not in case.config.get("observation", {})]
    if missing:
        raise ValueError(f"{case.name}/case.json lacks the required inputs: {', '.join(missing)}")
    alternatives = {"dark_flight_release": "meteoroid"}  # a release point is only needed without a meteoroid model
    return [
        f"no {key}: {meaning}"
        for key, meaning in OPTIONAL_INPUTS.items()
        if key not in case.config and alternatives.get(key) not in case.config
    ]


def _terrain_box(case: "Case", margin_km: float = 8.0, uprange_km: float = 25.0, downrange_km: float = 5.0):
    """Latitude and longitude ranges covering the strewn field.

    The box covers the ground track from ``uprange_km`` before the end point to ``downrange_km`` past it, every
    dark-flight release point and every find, with ``margin_km`` around them.
    """
    observation = case.observation
    start = np.radians([observation.start_lat_deg, observation.start_lon_deg])
    end = np.radians([observation.end_lat_deg, observation.end_lon_deg])
    km_per_deg = 111.2
    north = (end[0] - start[0]) * 180 / math.pi * km_per_deg
    east = (end[1] - start[1]) * 180 / math.pi * km_per_deg * math.cos(end[0])
    length = math.hypot(north, east)
    lats, lons = [observation.end_lat_deg], [observation.end_lon_deg]
    for distance in (-uprange_km, downrange_km):
        lats.append(observation.end_lat_deg + north / length * distance / km_per_deg)
        lons.append(observation.end_lon_deg + east / length * distance / (km_per_deg * math.cos(end[0])))
    for point in case.release_points:
        lats.append(point.release.lat_deg)
        lons.append(point.release.lon_deg)
    if case.config.get("recoveries"):
        for find in case.recoveries:
            lats.append(find.lat_deg)
            lons.append(find.lon_deg)
    lat_margin = margin_km / km_per_deg
    lon_margin = margin_km / (km_per_deg * math.cos(end[0]))
    return (
        (round(float(min(lats) - lat_margin), 3), round(float(max(lats) + lat_margin), 3)),
        (round(float(min(lons) - lon_margin), 3), round(float(max(lons) + lon_margin), 3)),
    )


def ensure_inputs(case: "Case", wind: bool = True, terrain: bool = True, log=print) -> None:
    """Fetch what a fall needs and does not have yet, into ``data/<fall>/``.

    - ERA5 pressure levels and near-surface fields for every pair of hours
      spanned by the wind times (ARCO-ERA5, no account).
    - Terrain over the end point and 25 km of ground track before it, with the
      EGM96 geoid height of the site (AWS Terrain Tiles, GeographicLib).

    Args:
        case (Case): The fall.
        wind (bool): Fetch missing ERA5 subsets.
        terrain (bool): Fetch the terrain if ``terrain.npz`` is missing.
        log (callable): Where to report what is fetched.
    """
    from .era5 import Era5SurfaceSubset, Era5WindSubset, fetch_arco_era5_surface, fetch_era5
    from .terrain import fetch_terrain, geoid_height_egm96

    site = case.observation
    if wind:
        levels = [Era5WindSubset.load(p) for p in sorted(case.data_dir.glob("era5_wind_subset*.npz"))]
        surfaces = [Era5SurfaceSubset.load(p) for p in sorted(case.data_dir.glob("era5_surface*.npz"))]
        for t in case.wind_times_utc:
            stamp = np.datetime64(t, "us")
            level = next((s for s in levels if s.time_utc[0] <= stamp <= s.time_utc[1]), None)
            if level is None:
                log(f"Fetching ERA5 pressure levels around {t:%Y-%m-%d %H:%M} UTC")
                level = fetch_era5(site.end_lat_deg, site.end_lon_deg, t)
                level.save(case.data_dir / f"era5_wind_subset_{t:%Y%m%dT%H}.npz")
                levels.append(level)
            if not any(np.array_equal(s.time_utc, level.time_utc) for s in surfaces):
                log(f"Fetching ERA5 near-surface fields around {t:%Y-%m-%d %H:%M} UTC")
                surface = fetch_arco_era5_surface(site.end_lat_deg, site.end_lon_deg, t)
                surface.save(case.data_dir / f"era5_surface_{t:%Y%m%dT%H}.npz")
                surfaces.append(surface)
    if terrain and not (case.data_dir / "terrain.npz").exists():
        lat_range, lon_range = _terrain_box(case)
        geoid = geoid_height_egm96(site.end_lat_deg, site.end_lon_deg)
        log(f"Fetching terrain over {lat_range} deg N, {lon_range} deg E (EGM96 geoid {geoid:+.2f} m)")
        fetch_terrain(lat_range, lon_range, geoid).save(case.data_dir / "terrain.npz")
        case.__dict__.pop("terrain", None)  # drop the cached "no terrain"
