"""Fall observations and meteoroid properties, with the Hamburg (2018) case."""

import csv
from dataclasses import dataclass
from datetime import date, datetime
from pathlib import Path

import numpy as np

from .geodesy import lla_to_ecef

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


@dataclass(frozen=True)
class MeteoroidProperties:
    """Physical properties of the meteoroid (thesis Sec. 6.1).

    Attributes:
        mass_kg (float): Initial mass [kg].
        shape_density_coefficient (float): K = Gamma A rho_m^(-2/3) [m^2 kg^(-2/3)].
        ablation_coefficient (float): sigma = Lambda / (2 Q Gamma) [s^2 m^-2].
        bulk_density_kg_m3 (float): Bulk density [kg/m^3].
        strength_pa (float): Aerodynamic strength of the initial body [Pa].
        strength_scaling_exponent (float): alpha in S_c = S_p (m_p / m_c)^alpha.
    """

    mass_kg: float
    shape_density_coefficient: float
    ablation_coefficient: float
    bulk_density_kg_m3: float
    strength_pa: float
    strength_scaling_exponent: float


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
