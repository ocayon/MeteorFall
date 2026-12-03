"""Shared fixtures: the Hamburg case, its atmosphere and wind, and MATLAB references."""

from pathlib import Path

import pytest
from scipy.io import loadmat

import meteorfall as mf

MATLAB_REFERENCE_DIR = mf.hamburg_2018_data_dir() / "matlab_reference"


def load_matlab_reference(name: str) -> dict:
    """Load one of the ``.mat`` files written by ``reference/matlab/make_reference.m``."""
    path = MATLAB_REFERENCE_DIR / f"{name}.mat"
    if not path.exists():
        pytest.skip(f"MATLAB reference {path} not available")
    return loadmat(path, squeeze_me=True, struct_as_record=False)


@pytest.fixture(scope="session")
def observation() -> mf.FallObservation:
    return mf.hamburg_2018()


@pytest.fixture(scope="session")
def properties() -> mf.MeteoroidProperties:
    return mf.hamburg_2018_thesis_baseline()


@pytest.fixture(scope="session")
def atmosphere(observation) -> mf.AtmosphereTable:
    return mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)


@pytest.fixture(scope="session")
def wind_subset() -> mf.GfsWindSubset:
    return mf.GfsWindSubset.load(mf.hamburg_2018_data_dir() / "gfs_wind_subset_20180117.npz")


@pytest.fixture(scope="session")
def wind(wind_subset, observation) -> mf.WindProfile:
    return mf.profile_from_gfs(wind_subset, observation.end_lat_deg, observation.end_lon_deg)


@pytest.fixture(scope="session")
def ephemeris() -> mf.EarthEphemeris:
    try:
        return mf.EarthEphemeris.default()
    except Exception as error:  # no kernel and no network
        pytest.skip(f"no JPL ephemeris available: {error}")


@pytest.fixture(scope="session")
def quick_reference() -> dict:
    return load_matlab_reference("quick")


@pytest.fixture(scope="session")
def fragmentation_reference() -> dict:
    return load_matlab_reference("fragmentation")


@pytest.fixture(scope="session")
def thesis_runs_path() -> Path:
    return mf.hamburg_2018_data_dir() / "thesis_baseline_runs.npz"
