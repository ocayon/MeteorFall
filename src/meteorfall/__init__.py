"""MeteorFall: meteoroid atmospheric flight, strewn field and pre-encounter orbit."""

from .atmosphere import AtmosphereTable, us76_density, us76_pressure, us76_temperature
from .cases import (
    DarkFlightRelease,
    FallObservation,
    MeteoroidProperties,
    RecoveredMeteorite,
    TrajectoryUncertainty,
    hamburg_2018,
    hamburg_2018_calibrated,
    hamburg_2018_data_dir,
    hamburg_2018_fall_uncertainty,
    hamburg_2018_recoveries,
    hamburg_2018_reference_orbit,
    hamburg_2018_thesis_baseline,
    hamburg_2018_uncertainty,
    hamburg_2018_winds,
    load_recoveries,
    novo_mesto_2020,
    novo_mesto_2020_dark_flight_release,
    novo_mesto_2020_data_dir,
    novo_mesto_2020_recoveries,
)
from .case import Case, check_inputs, ensure_inputs, list_cases, load_case
from .dynamics import FragmentDynamics, IntegrationSettings
from .era5 import Era5SurfaceSubset, Era5WindSubset, fetch_arco_era5_surface, fetch_era5, profile_from_era5
from .frames import EarthEphemeris
from .kepler import KeplerianElements, state_to_elements
from .orbit import GeocentricRadiant, OrbitSamples, geocentric_radiant, orbit_from_entry, orbit_monte_carlo
from .randomness import NumpyRandomSource, SequenceRandomSource
from .source_region import SourceRegionSummary, belt_zone, neo_group, tisserand_jupiter
from .simulation import (
    FallResult,
    FallUncertainty,
    FragmentRecord,
    MassBudget,
    Outcome,
    run_monte_carlo,
    simulate_fall,
)
from .strewn_field import (
    FieldStatistics,
    FindComparison,
    FindScore,
    MassRange,
    MonteCarloSummary,
    TrackFrame,
    compare_finds,
    recovered_statistics,
    representative_run,
)
from .terrain import TerrainGrid, fetch_terrain
from .wind import GfsWindSubset, WindError, WindProfile, perturbed_wind, profile_from_gfs, profile_from_sounding

__version__ = "0.1.0"
