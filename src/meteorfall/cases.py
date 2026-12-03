"""Fall observations and meteoroid properties, with the Hamburg (2018) case."""

import csv
from dataclasses import dataclass, replace
from datetime import date, datetime
import math
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from .fragmentation import FragmentationEvent
from .geodesy import ecef_to_enu_vector, ecef_to_lla, enu_to_ecef_vector, geodetic_height, lla_to_ecef

if TYPE_CHECKING:
    from .simulation import FallUncertainty
    from .wind import WindProfile

DATA_DIR = Path(__file__).resolve().parents[2] / "data"


@dataclass(frozen=True)
class FallObservation:
    """Observed fireball: endpoints of the luminous trajectory, speed and epoch.

    Attributes:
        name (str): Name of the fall.
        epoch_utc (datetime): Time of the first trajectory point (UTC, naive).
        start_lat_deg (float): Geodetic latitude of the first point [deg].
        start_lon_deg (float): Longitude of the first point [deg].
        start_height_m (float): Height of the first point [m].
        end_lat_deg (float): Geodetic latitude of the last point [deg].
        end_lon_deg (float): Longitude of the last point [deg].
        end_height_m (float): Height of the last point [m].
        entry_speed_m_s (float): Speed at the first point, Earth-fixed frame [m/s].
        ground_height_m (float): Height of the ground above the ellipsoid [m].
    """

    name: str
    epoch_utc: datetime
    start_lat_deg: float
    start_lon_deg: float
    start_height_m: float
    end_lat_deg: float
    end_lon_deg: float
    end_height_m: float
    entry_speed_m_s: float
    ground_height_m: float

    @property
    def start_ecef(self) -> np.ndarray:
        """ECEF position of the first trajectory point [m]."""
        return lla_to_ecef(self.start_lat_deg, self.start_lon_deg, self.start_height_m)

    @property
    def end_ecef(self) -> np.ndarray:
        """ECEF position of the last trajectory point [m]."""
        return lla_to_ecef(self.end_lat_deg, self.end_lon_deg, self.end_height_m)

    @property
    def direction_ecef(self) -> np.ndarray:
        """Unit vector from the first to the last point, ECEF."""
        chord = self.end_ecef - self.start_ecef
        return chord / np.linalg.norm(chord)

    def initial_state(self, mass_kg: float) -> np.ndarray:
        """State [x, y, z, vx, vy, vz, m] at the first point, ECEF.

        The velocity is the entry speed along the straight chord between the
        two observed points, as in the thesis code.

        Args:
            mass_kg (float): Initial mass [kg].

        Returns:
            np.ndarray: Initial state vector.
        """
        velocity = self.entry_speed_m_s * self.direction_ecef
        return np.concatenate([self.start_ecef, velocity, [mass_kg]])

    @property
    def radiant_slope_azimuth_deg(self) -> tuple[float, float]:
        """Elevation and azimuth (from north, through east) of the radiant at the end point [deg]."""
        east, north, up = ecef_to_enu_vector(-self.direction_ecef, self.end_lat_deg, self.end_lon_deg)
        return math.degrees(math.asin(up)), math.degrees(math.atan2(east, north)) % 360.0

    def with_offsets(self, slope_deg: float = 0.0, azimuth_deg: float = 0.0, speed_m_s: float = 0.0) -> "FallObservation":
        """The same fall with the radiant turned and the entry speed changed.

        The end point stays fixed (it is the best-determined point of the
        trajectory); the start point moves along the new line to the same height.

        Args:
            slope_deg (float): Change of the radiant elevation [deg].
            azimuth_deg (float): Change of the radiant azimuth [deg].
            speed_m_s (float): Change of the entry speed [m/s].

        Returns:
            FallObservation: The perturbed observation.
        """
        slope, azimuth = self.radiant_slope_azimuth_deg
        slope = math.radians(slope + slope_deg)
        azimuth = math.radians(azimuth + azimuth_deg)
        radiant = enu_to_ecef_vector(
            math.cos(slope) * math.sin(azimuth),
            math.cos(slope) * math.cos(azimuth),
            math.sin(slope),
            self.end_lat_deg,
            self.end_lon_deg,
        )
        end = self.end_ecef
        length = float(np.linalg.norm(self.start_ecef - end))
        for _ in range(8):
            height = geodetic_height(*(end + length * radiant))
            length += (self.start_height_m - height) / math.sin(slope)
        lat, lon, height = ecef_to_lla(*(end + length * radiant))
        return replace(
            self,
            start_lat_deg=lat,
            start_lon_deg=lon,
            start_height_m=height,
            entry_speed_m_s=self.entry_speed_m_s + speed_m_s,
        )


@dataclass(frozen=True)
class TrajectoryUncertainty:
    """One-sigma uncertainties of an observed trajectory (independent, Gaussian).

    Attributes:
        slope_deg (float): Radiant elevation [deg].
        azimuth_deg (float): Radiant azimuth [deg].
        speed_m_s (float): Entry speed [m/s].
    """

    slope_deg: float
    azimuth_deg: float
    speed_m_s: float


@dataclass(frozen=True)
class MeteoroidProperties:
    """Physical properties of the meteoroid (thesis Sec. 6.1).

    Attributes:
        mass_kg (float): Initial mass [kg].
        shape_density_coefficient (float): K = Gamma A rho_m^(-2/3) [m^2 kg^(-2/3)].
        ablation_coefficient (float): sigma = Lambda / (2 Q Gamma) [s^2 m^-2].
        bulk_density_kg_m3 (float): Bulk density [kg/m^3].
        strength_pa (float): Aerodynamic strength of the initial body [Pa]
            (thesis cascade; not used when ``events`` are given).
        strength_scaling_exponent (float): alpha in S_c = S_p (m_p / m_c)^alpha.
        events (tuple[FragmentationEvent, ...]): Observed fragmentation events
            of the main body, in order. Empty: the thesis cascade of binary
            breakups (:func:`~meteorfall.fragmentation.split_in_two`).
    """

    mass_kg: float
    shape_density_coefficient: float
    ablation_coefficient: float
    bulk_density_kg_m3: float
    strength_pa: float
    strength_scaling_exponent: float
    events: tuple[FragmentationEvent, ...] = ()


@dataclass(frozen=True)
class RecoveredMeteorite:
    """A recovered meteorite.

    Attributes:
        found_on (date): Date of the find.
        lat_deg (float): Latitude [deg].
        lon_deg (float): Longitude [deg].
        mass_kg (float): Mass [kg].
        note (str): Free-text note from the source.
    """

    found_on: date
    lat_deg: float
    lon_deg: float
    mass_kg: float
    note: str = ""


def hamburg_2018() -> FallObservation:
    """Hamburg (Michigan) fall of 2018-01-17, from Brown et al. (2019), Table 2."""
    return FallObservation(
        name="Hamburg 2018",
        epoch_utc=datetime(2018, 1, 17, 1, 8, 29),
        start_lat_deg=42.320,
        start_lon_deg=-83.567,
        start_height_m=83.02e3,
        end_lat_deg=42.451,
        end_lon_deg=-83.857,
        end_height_m=19.73e3,
        entry_speed_m_s=15.83e3,
        ground_height_m=260.0,
    )


def hamburg_2018_uncertainty(fit_only: bool = False) -> TrajectoryUncertainty:
    """Trajectory uncertainties of Brown et al. (2019), Table 2.

    Args:
        fit_only (bool): The lower bounds from the Monte Carlo of the
            trajectory fit, instead of the best overall estimate.

    Returns:
        TrajectoryUncertainty: Slope, azimuth and speed uncertainties.
    """
    if fit_only:
        return TrajectoryUncertainty(slope_deg=0.02, azimuth_deg=0.13, speed_m_s=10.0)
    return TrajectoryUncertainty(slope_deg=0.29, azimuth_deg=1.2, speed_m_s=50.0)


def hamburg_2018_reference_orbit() -> dict[str, tuple[float, float]]:
    """Orbit of Brown et al. (2019), Table 3: value and 1-sigma of each quantity.

    Keys: a [AU], e, i [deg], raan [deg], argp [deg], q [AU], Q [AU], T_J.
    """
    return {
        "a": (2.73, 0.05),
        "e": (0.661, 0.006),
        "i": (0.604, 0.11),
        "raan": (296.421, 0.03),
        "argp": (211.65, 0.3),
        "q": (0.926, 0.001),
        "Q": (4.5, 0.1),
        "T_J": (2.99, 0.003),
    }


def hamburg_2018_calibrated() -> MeteoroidProperties:
    """Hamburg with the fragmentation events observed by Brown et al. (2019).

    Mass 225 kg, their best fit, with K and sigma of their FM model (the same
    as the thesis). The main body fragments at the three events they observed,
    anchored to the observed heights:

    1. 48 km: minor, about 1 % of the mass ("not conclusive"; ~0.3 MPa).
    2. 26.5 km: onset of flare 1, about 50 % of the mass to dust (> 5 MPa).
    3. 22.6 km: onset of flare 2, terminal, more than 90 % of the rest to dust
       (> 7 MPa; the end mass of their model is about 1 kg).

    The model's dynamic pressures at these heights come out at 0.30, 5.6 and
    7.2 MPa, as Brown et al. report, and its fragments glow down to about
    20 km (observed end of the luminous trajectory: 19.73 km). The shed-fragment
    fractions and counts are not observed; they are set to give about 2 kg on
    the ground with the largest stones of a few hundred grams.
    """
    return MeteoroidProperties(
        mass_kg=225.0,
        shape_density_coefficient=0.0046,
        ablation_coefficient=0.004e-6,
        bulk_density_kg_m3=3400.0,
        strength_pa=0.3e6,
        strength_scaling_exponent=0.25,
        events=(
            FragmentationEvent(math.inf, dust_fraction=(0.003, 0.007), fragment_fraction=(0.0005, 0.002),
                               n_fragments=10, height_m=48.0e3),  # fmt: skip
            FragmentationEvent(math.inf, dust_fraction=(0.4, 0.6), fragment_fraction=(0.002, 0.01),
                               n_fragments=20, height_m=26.5e3),  # fmt: skip
            FragmentationEvent(math.inf, dust_fraction=(0.97, 0.995), fragment_fraction=(0.0, 0.0),
                               n_fragments=50, terminal=True, height_m=22.6e3),  # fmt: skip
        ),
    )


HAMBURG_2018_WIND_TIMES_UTC = (
    datetime(2018, 1, 17, 1, 8, 29),
    datetime(2018, 1, 17, 1, 30),
    datetime(2018, 1, 17, 2, 0),
    datetime(2018, 1, 17, 2, 30),
    datetime(2018, 1, 17, 3, 0),
)
"""Wind times of the Hamburg Monte Carlo: the fall, and every half hour to 03 UT.

Brown et al. (2019) found radiosonde winds interpolated to 03 UT matched the
finds better than winds at the fall time; when the wind changed is not known.
"""


def hamburg_2018_winds(source: str = "era5") -> tuple["WindProfile", ...]:
    """Wind profiles at the end point for each of :data:`HAMBURG_2018_WIND_TIMES_UTC`.

    Args:
        source (str): "era5" (hourly, cached subsets for 01-02 and 02-03 UT, with
            the near-surface fields) or "gfs" (00 and 06 UT analyses of the thesis).

    Returns:
        tuple[WindProfile, ...]: One profile per time.
    """
    from .era5 import Era5SurfaceSubset, Era5WindSubset, profile_from_era5
    from .wind import GfsWindSubset, profile_from_gfs

    site = hamburg_2018()
    data = hamburg_2018_data_dir()
    if source == "gfs":
        gfs = GfsWindSubset.load(data / "gfs_wind_subset_20180117.npz")
        day = datetime(2018, 1, 17)
        return tuple(
            profile_from_gfs(replace(gfs, time_event_s=(t - day).total_seconds()), site.end_lat_deg, site.end_lon_deg)
            for t in HAMBURG_2018_WIND_TIMES_UTC
        )
    if source != "era5":
        raise ValueError(f"unknown wind source {source!r}; use 'era5' or 'gfs'")
    hours = {  # pressure levels and near-surface fields, 01-02 and 02-03 UT
        "first": (Era5WindSubset.load(data / "era5_wind_subset_20180117.npz"),
                  Era5SurfaceSubset.load(data / "era5_surface_20180117.npz")),
        "second": (Era5WindSubset.load(data / "era5_wind_subset_20180117_0203.npz"),
                   Era5SurfaceSubset.load(data / "era5_surface_20180117_0203.npz")),
    }  # fmt: skip
    profiles = []
    for t in HAMBURG_2018_WIND_TIMES_UTC:
        levels, surface = hours["first" if t <= datetime(2018, 1, 17, 2) else "second"]
        profiles.append(profile_from_era5(levels, site.end_lat_deg, site.end_lon_deg, epoch_utc=t, surface=surface))
    return tuple(profiles)


def hamburg_2018_fall_uncertainty(winds: tuple["WindProfile", ...]) -> "FallUncertainty":
    """Uncertain inputs of the Hamburg Monte Carlo.

    - Trajectory: Brown et al.'s errors (:func:`hamburg_2018_uncertainty`).
    - Wind: one of ``winds`` per run (see :func:`hamburg_2018_winds`).
    - Heights of the observed fragmentation events: a common offset of
      +-300 m per run (assumption: the flare onsets are read from the light
      curve to a few hundred metres).
    - Fragment shapes: a factor of 0.67-1.33 on K for each fragment. 0.67 is a
      sphere (Gamma A = 0.58 x 1.21 against the fitted K's 1.04); the upper end
      is an assumption for flatter, higher-drag stones.

    Args:
        winds (tuple[WindProfile, ...]): Wind scenarios.

    Returns:
        FallUncertainty: The sampled inputs.
    """
    from .simulation import FallUncertainty

    return FallUncertainty(
        trajectory=hamburg_2018_uncertainty(),
        winds=tuple(winds),
        event_height_offset_m=(-300.0, 300.0),
        fragment_drag_factor=(0.67, 1.33),
    )


def hamburg_2018_thesis_baseline() -> MeteoroidProperties:
    """Meteoroid properties of the thesis baseline (Table 5, Sec. 7.1).

    These reproduce the saved runs in ``results/no_sens`` of the thesis code.
    """
    return MeteoroidProperties(
        mass_kg=150.0,
        shape_density_coefficient=0.0046,
        ablation_coefficient=0.004e-6,
        bulk_density_kg_m3=3400.0,
        strength_pa=0.3e6,
        strength_scaling_exponent=0.25,
    )


def hamburg_2018_data_dir() -> Path:
    """Directory with the Hamburg input data (wind) and reference results."""
    return DATA_DIR / "hamburg_2018"


def hamburg_2018_recoveries() -> list[RecoveredMeteorite]:
    """The 26 documented Hamburg recoveries, Brown et al. (2019), Table 4."""
    return load_recoveries(hamburg_2018_data_dir() / "recovered_meteorites.csv")


# Novo Mesto (2020) --------------------------------------------------------------


def novo_mesto_2020_data_dir() -> Path:
    """Directory with the Novo Mesto data (extracts of doi:10.5281/zenodo.23194261, CC BY 4.0)."""
    return DATA_DIR / "novo_mesto_2020"


def novo_mesto_2020() -> FallObservation:
    """Novo Mesto (Slovenia) fall of 2020-02-28, Vida et al. (submitted 2026).

    Begin and end points from the WMPL solver report
    (``trajectory/20200228_093032_report.txt``), initial speed from Table 3.
    Ground height 260 m, as in their dark-flight configuration.
    """
    return FallObservation(
        name="Novo Mesto 2020",
        epoch_utc=datetime(2020, 2, 28, 9, 30, 32),
        start_lat_deg=45.440491,
        start_lon_deg=15.323708,
        start_height_m=72569.27,
        end_lat_deg=45.855177,
        end_lon_deg=15.063850,
        end_height_m=17075.37,
        entry_speed_m_s=22.117e3,
        ground_height_m=260.0,
    )


@dataclass(frozen=True)
class DarkFlightRelease:
    """Start of the dark flight: where and how fast a stone leaves the luminous flight.

    Attributes:
        name (str): Label.
        epoch_utc (datetime): Time of the release (UTC, naive).
        lat_deg (float): Geodetic latitude [deg].
        lon_deg (float): Longitude [deg].
        height_m (float): Height [m].
        speed_m_s (float): Speed, Earth-fixed [m/s].
        radiant_azimuth_deg (float): Azimuth of the direction the stone comes
            from (from north, through east) [deg].
        radiant_elevation_deg (float): Elevation of that direction [deg].
        ground_height_m (float): Height of the ground [m].
    """

    name: str
    epoch_utc: datetime
    lat_deg: float
    lon_deg: float
    height_m: float
    speed_m_s: float
    radiant_azimuth_deg: float
    radiant_elevation_deg: float
    ground_height_m: float

    def observation(self) -> FallObservation:
        """A :class:`FallObservation` that starts at the release, for :func:`~meteorfall.simulate_fall`.

        Its end point lies 1 km along the direction of flight, so the initial
        state has the release position, speed and direction.
        """
        azimuth = math.radians(self.radiant_azimuth_deg)
        elevation = math.radians(self.radiant_elevation_deg)
        flight = -enu_to_ecef_vector(
            math.cos(elevation) * math.sin(azimuth),
            math.cos(elevation) * math.cos(azimuth),
            math.sin(elevation),
            self.lat_deg,
            self.lon_deg,
        )
        end_lat, end_lon, end_height = ecef_to_lla(*(lla_to_ecef(self.lat_deg, self.lon_deg, self.height_m) + 1000.0 * flight))
        return FallObservation(
            name=self.name,
            epoch_utc=self.epoch_utc,
            start_lat_deg=self.lat_deg,
            start_lon_deg=self.lon_deg,
            start_height_m=self.height_m,
            end_lat_deg=end_lat,
            end_lon_deg=end_lon,
            end_height_m=end_height,
            entry_speed_m_s=self.speed_m_s,
            ground_height_m=self.ground_height_m,
        )


def novo_mesto_2020_dark_flight_release() -> DarkFlightRelease:
    """Common release point of the published Novo Mesto dark flight.

    From ``dark_flight/darkflight_config.ini`` of the data record: the main
    terminal fragment slows to 3 km/s at 15.8 km (Sec. 4.5 of the article);
    reference time 09:30:32.27 UTC plus 4.37 s.
    """
    return DarkFlightRelease(
        name="Novo Mesto 2020, dark-flight release",
        epoch_utc=datetime(2020, 2, 28, 9, 30, 36, 638919),
        lat_deg=45.86436,
        lon_deg=15.05776,
        height_m=15.8e3,
        speed_m_s=3.0e3,
        radiant_azimuth_deg=155.809880,
        radiant_elevation_deg=47.388176,
        ground_height_m=260.0,
    )


def novo_mesto_2020_recoveries() -> list[RecoveredMeteorite]:
    """The three Novo Mesto stones, Vida et al. (submitted 2026), Table 2 (finder names omitted)."""
    return load_recoveries(novo_mesto_2020_data_dir() / "recovered_meteorites.csv")


def load_recoveries(path: Path) -> list[RecoveredMeteorite]:
    """Read recovered meteorites from a CSV file (columns date, lat_deg, lon_deg, mass_g, note).

    Lines starting with "#" are comments.

    Args:
        path (Path): CSV file.

    Returns:
        list[RecoveredMeteorite]: The finds.
    """
    with Path(path).open(newline="", encoding="utf-8") as file:
        rows = csv.DictReader(line for line in file if not line.startswith("#"))
        return [
            RecoveredMeteorite(
                found_on=date.fromisoformat(row["date"]),
                lat_deg=float(row["lat_deg"]),
                lon_deg=float(row["lon_deg"]),
                mass_kg=float(row["mass_g"]) / 1000.0,
                note=row["note"],
            )
            for row in rows
        ]
