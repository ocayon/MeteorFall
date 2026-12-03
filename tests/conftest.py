"""Shared fixtures: the Hamburg case, its atmosphere, wind and ephemeris."""

import pytest

import meteorfall as mf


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
