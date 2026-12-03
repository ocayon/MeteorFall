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
* ``monte_carlo`` (optional): ranges of the inputs drawn for each run;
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

import numpy as np

from .cases import DATA_DIR, DarkFlightRelease, FallObservation, MeteoroidProperties, TrajectoryUncertainty, load_recoveries
from .fragmentation import FragmentationEvent

if TYPE_CHECKING:
    from .cases import RecoveredMeteorite
    from .simulation import FallUncertainty
    from .terrain import TerrainGrid
    from .wind import WindProfile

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
    )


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
        """Observed luminous trajectory."""
        entry = self.config["observation"]
        return FallObservation(
            name=self.title,
            epoch_utc=_epoch(entry["epoch_utc"]),
            start_lat_deg=entry["start"]["lat_deg"],
            start_lon_deg=entry["start"]["lon_deg"],
            start_height_m=entry["start"]["height_m"],
            end_lat_deg=entry["end"]["lat_deg"],
            end_lon_deg=entry["end"]["lon_deg"],
            end_height_m=entry["end"]["height_m"],
            entry_speed_m_s=entry["entry_speed_m_s"],
            ground_height_m=entry["ground_height_m"],
        )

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
        return MeteoroidProperties(
            mass_kg=entry["mass_kg"],
            shape_density_coefficient=entry["shape_density_coefficient"],
            ablation_coefficient=entry["ablation_coefficient"],
            bulk_density_kg_m3=entry["bulk_density_kg_m3"],
            strength_pa=entry["strength_pa"],
            strength_scaling_exponent=entry["strength_scaling_exponent"],
            events=tuple(_event(e) for e in entry.get("events", ())),
        )

    @property
    def dark_flight_release(self) -> DarkFlightRelease | None:
        """Published release point of the dark flight, if given."""
        entry = self.config.get("dark_flight_release")
        if entry is None:
            return None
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

        Args:
            source (str): "era5" (cached pressure-level and near-surface subsets,
                matched to each time by their hours), "gfs" (cached GFS subset), or
                "sounding" (the radiosonde-format file named in ``case.json``; one
                profile, used for every time).

        Returns:
            tuple[WindProfile, ...]: One profile per time.
        """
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

    def fall_uncertainty(self, winds: tuple["WindProfile", ...]) -> "FallUncertainty":
        """Inputs drawn for each Monte Carlo run: trajectory, wind scenario, event heights, fragment shapes."""
        from .simulation import FallUncertainty

        entry = self.config.get("monte_carlo", {})
        return FallUncertainty(
            trajectory=self.trajectory_uncertainty,
            winds=tuple(winds),
            event_pressure_factor=_range(entry.get("event_pressure_factor")),
            event_height_offset_m=_range(entry.get("event_height_offset_m")),
            fragment_drag_factor=_range(entry.get("fragment_drag_factor")),
        )


def _range(values) -> tuple[float, float] | None:
    return None if values is None else (float(values[0]), float(values[1]))
