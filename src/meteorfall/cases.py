"""Fall observations, meteoroid properties and finds, and shortcuts to the falls in ``data/``."""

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

    def with_apparent_radiant(self, ra_deg: float, dec_deg: float) -> "FallObservation":
        """The same fall on the published apparent radiant instead of the chord between the two points.

        The apparent radiant (J2000 right ascension and declination of the direction the fireball came from,
        not corrected for the Earth's rotation or gravity) fixes the direction of the trajectory. The end point
        stays fixed and the start point moves along that line to its published height. Use it when the
        published trajectory is curved, so that the straight chord between its two points is off the radiant.

        Args:
            ra_deg (float): Apparent right ascension [deg].
            dec_deg (float): Apparent declination [deg].

        Returns:
            FallObservation: The observation on the radiant line.
        """
        from .frames import ecef_to_gcrs_matrix

        ra, dec = math.radians(ra_deg), math.radians(dec_deg)
        radiant_gcrs = np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])
        return self._with_radiant_ecef(ecef_to_gcrs_matrix(self.epoch_utc).T @ radiant_gcrs)

    def with_radiant_azimuth_elevation(self, azimuth_deg: float, elevation_deg: float, at: str = "start") -> "FallObservation":
        """The same fall on a radiant given as azimuth and elevation (apparent, ground-fixed) at one of its points.

        This is the form of WMPL's reports (radiant at the begin point). The end point stays fixed, as in
        :meth:`with_apparent_radiant`.

        Args:
            azimuth_deg (float): Radiant azimuth from north through east [deg].
            elevation_deg (float): Radiant elevation [deg].
            at (str): "start" or "end": the point whose local horizon the angles refer to.

        Returns:
            FallObservation: The observation on the radiant line.
        """
        if at not in ("start", "end"):
            raise ValueError(f"at must be 'start' or 'end', not {at!r}")
        lat, lon = (self.start_lat_deg, self.start_lon_deg) if at == "start" else (self.end_lat_deg, self.end_lon_deg)
        az, el = math.radians(azimuth_deg), math.radians(elevation_deg)
        return self._with_radiant_ecef(
            enu_to_ecef_vector(math.cos(el) * math.sin(az), math.cos(el) * math.cos(az), math.sin(el), lat, lon)
        )

    def _with_radiant_ecef(self, radiant_ecef: np.ndarray) -> "FallObservation":
        east, north, up = ecef_to_enu_vector(radiant_ecef, self.end_lat_deg, self.end_lon_deg)
        slope = math.degrees(math.asin(up))
        azimuth = math.degrees(math.atan2(east, north)) % 360.0
        chord_slope, chord_azimuth = self.radiant_slope_azimuth_deg
        return self.with_offsets(slope - chord_slope, (azimuth - chord_azimuth + 180.0) % 360.0 - 180.0)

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
        found_on (date | None): Date of the find (None if not published).
        lat_deg (float): Latitude [deg].
        lon_deg (float): Longitude [deg].
        mass_kg (float): Mass [kg].
        note (str): Free-text note from the source.
    """

    found_on: date | None
    lat_deg: float
    lon_deg: float
    mass_kg: float
    note: str = ""


# The falls -----------------------------------------------------------------------
#
# Each fall is a folder data/<name>/ with a case.json that holds its values and
# their sources (meteorfall.case.load_case). The functions below are shortcuts
# for the two falls used throughout the code and the tests.


def _case(name: str):
    from .case import load_case

    return load_case(name)


def hamburg_2018() -> FallObservation:
    """Hamburg (Michigan) fall of 2018-01-17, Brown et al. (2019), Table 2 (``data/hamburg_2018/case.json``)."""
    return _case("hamburg_2018").observation


def hamburg_2018_uncertainty(fit_only: bool = False) -> TrajectoryUncertainty:
    """Trajectory uncertainties of Brown et al. (2019), Table 2.

    Args:
        fit_only (bool): The lower bounds from the Monte Carlo of the
            trajectory fit, instead of the best overall estimate.
    """
    case = _case("hamburg_2018")
    if fit_only:
        entry = case.config["trajectory_uncertainty"]["fit_only"]
        return TrajectoryUncertainty(entry["slope_deg"], entry["azimuth_deg"], entry["speed_m_s"])
    return case.trajectory_uncertainty


def hamburg_2018_reference_orbit() -> dict[str, tuple[float, float]]:
    """Orbit of Brown et al. (2019), Table 3: value and 1-sigma (a [AU], e, i, raan, argp [deg], q, Q [AU], T_J)."""
    return _case("hamburg_2018").reference_orbit


def hamburg_2018_calibrated() -> MeteoroidProperties:
    """Hamburg with the fragmentation events observed by Brown et al. (2019), at the observed heights.

    225 kg; events at 48 km (minor), 26.5 km (flare 1, ~50 % to dust) and
    22.6 km (flare 2, terminal, > 90 % to dust). The model's dynamic pressures
    there come out at 0.30, 5.6 and 7.2 MPa, as Brown et al. report, and its
    fragments glow down to about 20 km (observed: 19.73 km). Sources in
    ``data/hamburg_2018/case.json`` (variant "calibrated").
    """
    return _case("hamburg_2018").meteoroid("calibrated")


def hamburg_2018_thesis_baseline() -> MeteoroidProperties:
    """Meteoroid of the thesis baseline (Table 5, Sec. 7.1), the binary cascade (variant "thesis").

    These reproduce the saved runs in ``results/no_sens`` of the thesis code.
    """
    return _case("hamburg_2018").meteoroid("thesis")


def hamburg_2018_winds(source: str = "era5") -> tuple["WindProfile", ...]:
    """Hamburg winds at the fall time and every half hour to 03 UT (:meth:`meteorfall.case.Case.winds`)."""
    return _case("hamburg_2018").winds(source)


def hamburg_2018_fall_uncertainty(winds: tuple["WindProfile", ...]) -> "FallUncertainty":
    """Inputs drawn for each Hamburg Monte Carlo run (:meth:`meteorfall.case.Case.fall_uncertainty`)."""
    return _case("hamburg_2018").fall_uncertainty(winds)


def hamburg_2018_data_dir() -> Path:
    """``data/hamburg_2018/``."""
    return DATA_DIR / "hamburg_2018"


def hamburg_2018_recoveries() -> list[RecoveredMeteorite]:
    """The 26 documented Hamburg recoveries, Brown et al. (2019), Table 4."""
    return _case("hamburg_2018").recoveries


def novo_mesto_2020_data_dir() -> Path:
    """``data/novo_mesto_2020/`` (extracts of doi:10.5281/zenodo.23194261, CC BY 4.0)."""
    return DATA_DIR / "novo_mesto_2020"


def novo_mesto_2020() -> FallObservation:
    """Novo Mesto (Slovenia) fall of 2020-02-28, Vida et al. (submitted 2026) (``data/novo_mesto_2020/case.json``)."""
    return _case("novo_mesto_2020").observation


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
    """Common release point of the published Novo Mesto dark flight (15.8 km, 3 km/s)."""
    return _case("novo_mesto_2020").dark_flight_release


def novo_mesto_2020_recoveries() -> list[RecoveredMeteorite]:
    """The three Novo Mesto stones, Vida et al. (submitted 2026), Table 2 (finder names omitted)."""
    return _case("novo_mesto_2020").recoveries


def load_recoveries(path: Path) -> list[RecoveredMeteorite]:
    """Read recovered meteorites from a CSV file (columns date, lat_deg, lon_deg, mass_g, note).

    Lines starting with "#" are comments. The date may be left empty when it is not published.

    Args:
        path (Path): CSV file.

    Returns:
        list[RecoveredMeteorite]: The finds.
    """
    with Path(path).open(newline="", encoding="utf-8") as file:
        rows = csv.DictReader(line for line in file if not line.startswith("#"))
        return [
            RecoveredMeteorite(
                found_on=date.fromisoformat(row["date"]) if row["date"].strip() else None,
                lat_deg=float(row["lat_deg"]),
                lon_deg=float(row["lon_deg"]),
                mass_kg=float(row["mass_g"]) / 1000.0,
                note=row["note"],
            )
            for row in rows
        ]
