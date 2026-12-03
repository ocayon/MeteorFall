"""Fall observations and meteoroid properties, with the Hamburg (2018) case."""

import csv
from dataclasses import dataclass, replace
from datetime import date, datetime
import math
from pathlib import Path

import numpy as np

from .fragmentation import FragmentationEvent
from .geodesy import ecef_to_enu_vector, ecef_to_lla, enu_to_ecef_vector, geodetic_height, lla_to_ecef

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
    as the thesis). The main body fragments at three observed events:

    1. 0.3 MPa (48 km): minor, about 1 % of the mass ("not conclusive").
    2. 5.6 MPa: flare 1, onset 26.5 km, about 50 % of the mass to dust. The
       pressure is that of the model body at 26.5 km; Brown et al. give > 5 MPa.
    3. 6.7 MPa: flare 2, terminal, more than 90 % of the rest to dust (the end
       mass of their model is about 1 kg). Brown et al. give > 7 MPa at the
       22.6 km onset; the model body, after losing half its mass at flare 1,
       reaches 7 MPa only in some runs, so the event is set at 6.7 MPa and
       starts at about 24 km.

    The shed-fragment fractions and counts are not observed; they are set to
    give about 2 kg on the ground with the largest stones of a few hundred grams.
    """
    return MeteoroidProperties(
        mass_kg=225.0,
        shape_density_coefficient=0.0046,
        ablation_coefficient=0.004e-6,
        bulk_density_kg_m3=3400.0,
        strength_pa=0.3e6,
        strength_scaling_exponent=0.25,
        events=(
            FragmentationEvent(0.3e6, dust_fraction=(0.003, 0.007), fragment_fraction=(0.0005, 0.002), n_fragments=10),
            FragmentationEvent(5.6e6, dust_fraction=(0.4, 0.6), fragment_fraction=(0.002, 0.01), n_fragments=20),
            FragmentationEvent(6.7e6, dust_fraction=(0.97, 0.995), fragment_fraction=(0.0, 0.0), n_fragments=50,
                               terminal=True),  # fmt: skip
        ),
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
    path = hamburg_2018_data_dir() / "recovered_meteorites.csv"
    with path.open(newline="", encoding="utf-8") as file:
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
