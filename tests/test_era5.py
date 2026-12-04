"""ERA5 winds: interpolation, height and omega conversion, caching and the ARCO block reader.

All tests but the last run offline on synthetic data; the last one fetches
the Hamburg box from ARCO-ERA5 (marked slow, skipped without network).
"""

from datetime import datetime, timedelta, timezone
import struct
import warnings

import numpy as np
import pytest

import meteorfall as mf
from meteorfall import era5
from meteorfall.constants import G0
from meteorfall.geodesy import ecef_to_enu_vector

EPOCH = datetime(2018, 1, 17, 1, 8, 29)
LAT, LON = 42.451, -83.857
WEIGHT = (8 * 60 + 29) / 3600.0  # of the 02 UT field at the event
# Synthetic levels sit at these geometric heights (descending, i.e. by ascending pressure)
LEVEL_HEIGHTS_M = np.array([31000.0, 20000.0, 16000.0, 12000.0, 10000.0, 5000.0, 2000.0, 1000.0])


def geopotential_of_height(height_m: np.ndarray) -> np.ndarray:
    """Inverse of the geometric-height conversion: Phi = g0 R h / (R + h)."""
    return G0 * era5.EARTH_RADIUS_M * height_m / (era5.EARTH_RADIUS_M + height_m)


def linear_east(height_m, lat_deg, lon_deg, weight):
    return 1e-3 * height_m + 2.0 * (lat_deg - 42.0) + 3.0 * (lon_deg - 276.0) + 4.0 * weight


def linear_north(height_m, lat_deg, lon_deg, weight):
    return -0.5e-3 * height_m + 1.0 * (lat_deg - 42.0) - 2.0 * (lon_deg - 276.0) - 6.0 * weight


def synthetic_subset(
    omega_pa_s: float = 0.0,
    temperature_k: float = 250.0,
    lat_deg: np.ndarray = np.arange(41.5, 43.25, 0.25),
    lon_deg: np.ndarray = np.arange(275.25, 277.25, 0.25),
) -> era5.Era5WindSubset:
    """ERA5-like box whose winds are linear in latitude, longitude, time and height.

    The geopotential puts every level at a fixed geometric height, so the
    bilinear, time-linear and height-linear interpolations are exact.
    """
    pressure = np.array([mf.us76_pressure(h) for h in LEVEL_HEIGHTS_M])
    t = np.array([0.0, 1.0])[:, None, None, None]
    h = LEVEL_HEIGHTS_M[None, :, None, None]
    lat = lat_deg[None, None, :, None]
    lon = lon_deg[None, None, None, :]
    shape = (2, LEVEL_HEIGHTS_M.size, lat_deg.size, lon_deg.size)
    return era5.Era5WindSubset(
        lat_deg=lat_deg,
        lon_deg=lon_deg,
        pressure_pa=pressure,
        time_utc=np.array(["2018-01-17T01:00", "2018-01-17T02:00"], dtype="datetime64[s]"),
        epoch_utc=EPOCH,
        east=linear_east(h, lat, lon, t) + np.zeros(shape),
        north=linear_north(h, lat, lon, t) + np.zeros(shape),
        omega=np.full(shape, omega_pa_s),
        temperature=np.full(shape, temperature_k),
        geopotential=np.broadcast_to(geopotential_of_height(h), shape).copy(),
        source="synthetic",
    )


def profile_enu(profile: mf.WindProfile, z: float, lat_deg: float = LAT, lon_deg: float = LON) -> np.ndarray:
    return ecef_to_enu_vector(np.array(profile.velocity_at(z)), lat_deg, lon_deg)


def test_bracketing_hours():
    assert era5.bracketing_hours(EPOCH) == (datetime(2018, 1, 17, 1), datetime(2018, 1, 17, 2))
    assert era5.bracketing_hours(datetime(2018, 1, 17, 1)) == (datetime(2018, 1, 17, 1), datetime(2018, 1, 17, 2))
    assert era5.bracketing_hours(datetime(2018, 1, 31, 23, 59, 59)) == (datetime(2018, 1, 31, 23), datetime(2018, 2, 1))
    cet = timezone(timedelta(hours=1))
    assert era5.bracketing_hours(datetime(2018, 1, 17, 2, 8, 29, tzinfo=cet))[0] == datetime(2018, 1, 17, 1)


def test_geometric_height_from_geopotential():
    """h = R Z / (R - Z): 10 km of geopotential height is 15.7 m higher, 30 km is 142 m higher."""
    radius = era5.EARTH_RADIUS_M
    assert era5.geometric_height_from_geopotential(0.0) == 0.0
    assert era5.geometric_height_from_geopotential(G0 * 10000.0) == pytest.approx(radius * 1e4 / (radius - 1e4))
    assert era5.geometric_height_from_geopotential(G0 * 30000.0) - 30000.0 == pytest.approx(141.9, abs=0.1)
    heights = np.array([0.0, 260.0, 5000.0, 30000.0, 48000.0])
    round_trip = era5.geometric_height_from_geopotential(geopotential_of_height(heights))
    np.testing.assert_allclose(round_trip, heights, atol=1e-8)
    assert era5.gravity_at_height(0.0) == G0
    assert era5.gravity_at_height(30000.0) == pytest.approx(G0 * (radius / (radius + 30000.0)) ** 2)


def test_omega_to_vertical_speed():
    """omega = +1 Pa/s (sinking air) at 500 hPa and 250 K: rho = 0.697 kg/m^3, w = -0.147 m/s."""
    w = era5.vertical_speed_from_omega(1.0, 50000.0, 250.0, 5500.0)
    density = 50000.0 / (era5.R_DRY_AIR * 250.0)
    assert density == pytest.approx(0.6967, abs=1e-4)
    assert w == pytest.approx(-1.0 / (density * era5.gravity_at_height(5500.0)), rel=1e-12)
    assert w == pytest.approx(-0.1466, abs=1e-4)
    assert era5.vertical_speed_from_omega(-1.0, 50000.0, 250.0, 5500.0) == pytest.approx(-w)


def test_column_puts_levels_at_their_geopotential_height():
    column = synthetic_subset().column(LAT, LON)
    np.testing.assert_allclose(column.height_m, np.sort(LEVEL_HEIGHTS_M), atol=1e-6)
    assert np.all(np.diff(column.pressure_pa) < 0.0)
    lon = LON % 360.0
    np.testing.assert_allclose(column.east_m_s, linear_east(column.height_m, LAT, lon, WEIGHT), atol=1e-9)
    np.testing.assert_allclose(column.north_m_s, linear_north(column.height_m, LAT, lon, WEIGHT), atol=1e-9)


def test_profile_is_bilinear_time_linear_and_height_linear():
    profile = era5.profile_from_era5(synthetic_subset(), LAT, LON)
    lon = LON % 360.0
    for z in (1000.0, 1500.0, 2000.0, 7500.0, 10000.0, 14500.0, 25000.0, 29500.0):
        east, north, up = profile_enu(profile, z)
        assert east == pytest.approx(linear_east(z, LAT, lon, WEIGHT), abs=1e-9)
        assert north == pytest.approx(linear_north(z, LAT, lon, WEIGHT), abs=1e-9)
        assert up == pytest.approx(0.0, abs=1e-12)
    for z in (0.0, 500.0):  # below the lowest level: the lowest-level wind is kept
        assert profile_enu(profile, z)[0] == pytest.approx(linear_east(1000.0, LAT, lon, WEIGHT), abs=1e-9)


def test_time_interpolation_between_the_two_hours():
    subset = synthetic_subset()
    assert subset.time_weight() == pytest.approx(WEIGHT)
    east_at = {}
    for minutes in (0, 30, 60):
        column = subset.column(LAT, LON, datetime(2018, 1, 17, 1) + timedelta(minutes=minutes))
        east_at[minutes] = column.east_m_s[-1]
    assert east_at[30] - east_at[0] == pytest.approx(2.0)
    assert east_at[60] - east_at[0] == pytest.approx(4.0)
    for outside in (datetime(2018, 1, 17, 0, 59), datetime(2018, 1, 17, 2, 0, 1)):
        with pytest.raises(ValueError, match="outside the subset hours"):
            subset.column(LAT, LON, outside)


def test_omega_is_converted_with_era5_pressure_and_temperature():
    subset = synthetic_subset(omega_pa_s=1.0, temperature_k=230.0)
    column = subset.column(LAT, LON)
    expected = -era5.R_DRY_AIR * 230.0 / (column.pressure_pa * era5.gravity_at_height(column.height_m))
    np.testing.assert_allclose(column.up_m_s, expected, rtol=1e-12)
    profile = era5.profile_from_era5(subset, LAT, LON, altitude_m=np.arange(0.0, 40000.0 + 1.0, 500.0))
    for z, w in zip(column.height_m[:-1], expected[:-1], strict=True):  # levels on the 500 m grid
        assert profile_enu(profile, round(z))[2] == pytest.approx(w, rel=1e-9)
    # above the top level (31 km here) the wind falls linearly to zero over the taper (5 km), and is zero above
    taper = mf.wind.DEFAULT_TAPER_M
    top = column.height_m[-1]
    at_top = np.array(profile.velocity_at(top))
    assert np.array(profile.velocity_at(top + 0.5 * taper)) == pytest.approx(0.5 * at_top, rel=1e-6)
    assert profile.velocity_at(top + taper + 500.0) == (0.0, 0.0, 0.0)


def test_site_outside_the_box_is_an_error():
    with pytest.raises(ValueError, match="outside the ERA5 box"):
        synthetic_subset().column(45.0, LON)


def test_box_crossing_the_prime_meridian():
    grid_lat = np.arange(90.0, -90.25, -0.25)
    grid_lon = np.arange(0.0, 360.0, 0.25)
    lat_index, lon_index, lon_box = era5._box_indices(grid_lat, grid_lon, 51.48, -0.0015, 0.5)
    np.testing.assert_array_equal(grid_lat[lat_index], [51.0, 51.25, 51.5, 51.75])
    np.testing.assert_array_equal(grid_lon[lon_index], [359.5, 359.75, 0.0, 0.25])
    np.testing.assert_array_equal(lon_box, [359.5, 359.75, 360.0, 360.25])  # continuous across the meridian
    subset = synthetic_subset(lat_deg=grid_lat[lat_index], lon_deg=lon_box)
    assert subset.box_longitude(-0.0015) == pytest.approx(359.9985)
    east_from_negative = profile_enu(era5.profile_from_era5(subset, 51.48, -0.0015), 10000.0, 51.48, -0.0015)
    east_from_positive = profile_enu(era5.profile_from_era5(subset, 51.48, 359.9985), 10000.0, 51.48, 359.9985)
    np.testing.assert_allclose(east_from_negative, east_from_positive, atol=1e-9)
    assert east_from_negative[0] == pytest.approx(linear_east(10000.0, 51.48, 359.9985, WEIGHT), abs=1e-9)


def test_save_load_round_trip(tmp_path):
    subset = synthetic_subset(omega_pa_s=0.3)
    path = tmp_path / "subset.npz"
    subset.save(path)
    loaded = era5.Era5WindSubset.load(path)
    for name in ("lat_deg", "lon_deg", "pressure_pa", "time_utc"):
        np.testing.assert_array_equal(getattr(loaded, name), getattr(subset, name))
    for name in era5.ERA5_FIELDS:
        np.testing.assert_array_equal(getattr(loaded, name), getattr(subset, name).astype(np.float32))
    assert loaded.epoch_utc == EPOCH
    assert loaded.source == "synthetic"
    assert "Copernicus Climate Change Service" in loaded.attribution
    with np.load(path, allow_pickle=False) as data:  # readable with NumPy alone, nothing pickled
        assert data["east"].dtype == np.float32
    original = era5.profile_from_era5(subset, LAT, LON)
    reloaded = era5.profile_from_era5(loaded, LAT, LON)
    np.testing.assert_allclose(reloaded.velocity_ecef, original.velocity_ecef, rtol=1e-6, atol=1e-6)


def test_fetch_uses_the_cache_and_falls_back_to_the_cds(tmp_path, monkeypatch):
    subset = synthetic_subset()

    def unreachable(*args, **kwargs):
        raise OSError("no network")

    monkeypatch.setattr(era5, "fetch_arco_era5", unreachable)
    monkeypatch.setattr(era5, "fetch_cds_era5", lambda *args, **kwargs: subset)
    with pytest.warns(RuntimeWarning, match="ARCO-ERA5 failed"):
        fetched = era5.fetch_era5(LAT, LON, EPOCH, cache_dir=tmp_path)
    assert fetched is subset
    path = era5.cache_path(tmp_path, LAT, LON, EPOCH, 1.0)
    assert path.exists()

    monkeypatch.setattr(era5, "fetch_cds_era5", unreachable)
    cached = era5.fetch_era5(LAT, LON, EPOCH, cache_dir=tmp_path)  # no fetch: read from the cache
    np.testing.assert_array_equal(cached.east, subset.east.astype(np.float32))
    with pytest.warns(RuntimeWarning), pytest.raises(RuntimeError, match="could not fetch ERA5"):
        era5.fetch_era5(LAT, LON, EPOCH, cache_dir=tmp_path, refresh=True)
    with pytest.raises(ValueError):
        era5.fetch_era5(LAT, LON, EPOCH, cache_dir=tmp_path, box_deg=0.1)


def reorder_blosc_blocks(frame: bytes) -> bytes:
    """Store the blocks of a Blosc frame in reverse index order (multithreaded compression shuffles them too)."""
    nbytes, blocksize, cbytes = struct.unpack("<iii", frame[4:16])
    n_blocks = -(-nbytes // blocksize)
    starts = np.frombuffer(frame[16 : 16 + 4 * n_blocks], dtype="<i4")
    stored = np.sort(starts)
    next_start = dict(zip(stored.tolist(), np.append(stored[1:], cbytes).tolist(), strict=True))
    blocks = [frame[s : next_start[s]] for s in starts.tolist()]
    offset = 16 + 4 * n_blocks
    new_starts = np.empty(n_blocks, dtype="<i4")
    for block in reversed(range(n_blocks)):
        new_starts[block] = offset
        offset += len(blocks[block])
    return frame[:16] + new_starts.tobytes() + b"".join(blocks[block] for block in reversed(range(n_blocks)))


def test_blosc_block_reader_matches_full_decompression():
    numcodecs = pytest.importorskip("numcodecs")
    rng = np.random.default_rng(1)
    shape = (4, 199, 1001)  # 3.2 MB: several Blosc blocks per level and a short final block
    arrays = {key: np.cumsum(rng.normal(size=shape), axis=2).astype(np.float32) for key in ("a", "b")}
    codec = numcodecs.Blosc(cname="lz4", clevel=5, shuffle=numcodecs.Blosc.SHUFFLE, blocksize=16384)
    objects = {key: bytes(codec.encode(array)) for key, array in arrays.items()}
    nbytes, blocksize, _ = struct.unpack("<iii", objects["a"][4:16])
    assert nbytes // blocksize >= 4 and nbytes % blocksize != 0
    objects["b"] = reorder_blosc_blocks(objects["b"])
    reordered = np.frombuffer(numcodecs.blosc.decompress(objects["b"]), dtype="<f4").reshape(shape)
    assert np.array_equal(reordered, arrays["b"])
    requested = []

    def fetch_ranges(paths, starts, ends):
        requested.extend(e - s for s, e in zip(starts, ends, strict=True))
        return [objects[p][s:e] for p, s, e in zip(paths, starts, ends, strict=True)]

    for rows in ((10, 17), (0, 1), (190, 199), (198, 199)):  # the last rows lie in the short final block
        requested.clear()
        rows_a, rows_b = era5.read_blosc_rows(fetch_ranges, ["a", "b"], shape, *rows)
        np.testing.assert_array_equal(rows_a, arrays["a"][:, rows[0] : rows[1]])
        np.testing.assert_array_equal(rows_b, arrays["b"][:, rows[0] : rows[1]])
        assert sum(requested) < len(objects["a"]) + len(objects["b"])


def test_subset_from_a_cds_netcdf_layout():
    """CDS files: valid_time, descending pressure levels and latitudes, longitudes in -180..180."""
    xr = pytest.importorskip("xarray")
    times = np.array(["2018-01-17T00:00", "2018-01-17T01:00", "2018-01-17T02:00"], dtype="datetime64[ns]")
    levels = np.array([1000.0, 850.0, 500.0, 250.0, 100.0, 10.0])
    lat = np.arange(43.5, 41.0, -0.25)
    lon = np.arange(-85.0, -82.5, 0.25)
    rng = np.random.default_rng(2)
    dims = ("valid_time", "pressure_level", "latitude", "longitude")
    shape = (times.size, levels.size, lat.size, lon.size)
    dataset = xr.Dataset(
        {name: (dims, rng.normal(size=shape)) for name in ("u", "v", "w", "t", "z")},
        coords={
            "valid_time": times, "pressure_level": levels, "latitude": lat, "longitude": lon,
            "number": 0, "expver": ("valid_time", ["0001"] * times.size),
        },
    )  # fmt: skip
    subset = era5._subset_from_dataset(
        dataset, era5.CDS_NETCDF_VARIABLES, "valid_time", "pressure_level", EPOCH, LAT, LON, 1.0, "test"
    )
    np.testing.assert_array_equal(subset.lat_deg, np.arange(41.5, 43.5, 0.25))
    np.testing.assert_array_equal(subset.lon_deg, np.arange(275.25, 277.25, 0.25))
    np.testing.assert_array_equal(subset.pressure_pa, levels[::-1] * 100.0)
    for name, variable in era5.CDS_NETCDF_VARIABLES.items():
        for k, hour in enumerate(times[1:]):
            expected = dataset[variable].sel(
                valid_time=hour,
                pressure_level=subset.pressure_pa / 100.0,
                latitude=subset.lat_deg,
                longitude=subset.lon_deg - 360.0,
            )
            np.testing.assert_array_equal(getattr(subset, name)[k], expected.values.astype(np.float32))


@pytest.mark.slow
def test_fetch_hamburg_from_arco(tmp_path):
    """Live read of the Hamburg box from ARCO-ERA5 (about 170 MB of ranged reads)."""
    for module in ("xarray", "zarr", "gcsfs", "numcodecs"):
        pytest.importorskip(module)
    import gcsfs

    try:
        gcsfs.GCSFileSystem(token="anon").info(f"{era5.ARCO_ERA5_STORE}/.zattrs")
    except Exception as error:  # no network or the store moved
        pytest.skip(f"ARCO-ERA5 not reachable: {error}")

    observation = mf.hamburg_2018()
    lat, lon = observation.end_lat_deg, observation.end_lon_deg
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)  # the block reader must work, without fallbacks
        subset = era5.fetch_era5(lat, lon, observation.epoch_utc, cache_dir=tmp_path, source="arco")
    assert len(list(tmp_path.glob("era5_*.npz"))) == 1
    assert subset.pressure_pa.size == 37
    assert subset.time_utc.tolist() == [datetime(2018, 1, 17, 1), datetime(2018, 1, 17, 2)]
    assert subset.source.startswith("ARCO-ERA5 (ERA5)")

    column = subset.column(lat, lon)
    level_height = dict(zip(column.pressure_pa / 100.0, column.height_m, strict=True))
    assert 9000.0 < level_height[250.0] < 11500.0
    assert 45000.0 < level_height[1.0] < 52000.0
    assert -500.0 < level_height[1000.0] < 500.0
    assert np.all(np.hypot(column.east_m_s, column.north_m_s) < 150.0)
    assert np.all(np.abs(column.up_m_s) < 2.0)
    profile = era5.profile_from_era5(subset, lat, lon)
    assert np.hypot(*profile_enu(profile, 10000.0, lat, lon)[:2]) > 5.0

    committed = mf.hamburg_2018_data_dir() / "era5_wind_subset_20180117.npz"
    if committed.exists():
        np.testing.assert_array_equal(subset.east, era5.Era5WindSubset.load(committed).east)


def synthetic_surface(ground_m: float = 1500.0) -> era5.Era5SurfaceSubset:
    """Uniform near-surface fields: ground at ``ground_m``, 10 m wind 1 m/s east, 100 m wind 2 m/s east."""
    lat_deg, lon_deg = np.arange(41.5, 43.25, 0.25), np.arange(275.25, 277.25, 0.25)
    shape = (2, lat_deg.size, lon_deg.size)
    return era5.Era5SurfaceSubset(
        lat_deg=lat_deg,
        lon_deg=lon_deg,
        time_utc=np.array(["2018-01-17T01:00", "2018-01-17T02:00"], dtype="datetime64[s]"),
        surface_pressure=np.full(shape, mf.us76_pressure(ground_m)),
        surface_geopotential=np.full(shape, geopotential_of_height(np.array(ground_m))),
        east_10m=np.full(shape, 1.0),
        north_10m=np.zeros(shape),
        east_100m=np.full(shape, 2.0),
        north_100m=np.zeros(shape),
        source="synthetic",
    )


def test_surface_fields_replace_levels_below_the_ground():
    """Levels under the ground are dropped; the bottom is the 10 m and 100 m wind above the ERA5 ground."""
    grid = np.arange(0.0, 32001.0, 10.0)
    profile = era5.profile_from_era5(synthetic_subset(), LAT, LON, altitude_m=grid, surface=synthetic_surface())
    assert profile_enu(profile, 1000.0) == pytest.approx([1.0, 0.0, 0.0], abs=1e-9)  # the 1000 m level is underground
    assert profile_enu(profile, 1510.0) == pytest.approx([1.0, 0.0, 0.0], abs=1e-9)
    assert profile_enu(profile, 1600.0) == pytest.approx([2.0, 0.0, 0.0], abs=1e-9)
    upper = era5.profile_from_era5(synthetic_subset(), LAT, LON, altitude_m=grid)
    assert profile_enu(profile, 5000.0) == pytest.approx(profile_enu(upper, 5000.0))  # above: the pressure levels


def test_surface_subset_save_and_load(tmp_path):
    surface = synthetic_surface()
    surface.save(tmp_path / "surface.npz")
    loaded = era5.Era5SurfaceSubset.load(tmp_path / "surface.npz")
    column = loaded.column(LAT, LON, EPOCH)
    assert column.ground_height_m == pytest.approx(1500.0, abs=1e-3)
    assert column.east_100m == pytest.approx(2.0)


def test_default_grid_reaches_the_top_level_and_keeps_the_nodes_below():
    """Issue #40: the default grid ends at the 1 hPa level (31 km in the synthetic box), not at 30 km."""
    subset = synthetic_subset()
    top = subset.column(LAT, LON).height_m[-1]
    profile = era5.profile_from_era5(subset, LAT, LON)
    assert profile.altitude_m[-1] == pytest.approx(500.0 * np.floor(top / 500.0))
    assert profile.altitude_m[-1] > 30000.0
    assert np.diff(profile.altitude_m) == pytest.approx(500.0)
    old = era5.profile_from_era5(subset, LAT, LON, altitude_m=np.arange(0.0, 30000.0 + 1.0, 500.0))
    np.testing.assert_array_equal(profile.velocity_ecef[: old.altitude_m.size], old.velocity_ecef)  # same nodes
    # no step at the top of the grid: the wind falls off over the taper
    grid_top = profile.altitude_m[-1]
    below, above = np.array(profile.velocity_at(grid_top - 1.0)), np.array(profile.velocity_at(grid_top + 1.0))
    assert np.linalg.norm(below) > 10.0
    assert np.linalg.norm(above - below) < 1e-2 * np.linalg.norm(below)
    assert profile.velocity_at(grid_top + profile.taper_m) == (0.0, 0.0, 0.0)


def test_default_altitude_grid():
    assert era5.default_altitude_grid(48123.0)[-1] == 48000.0
    assert era5.default_altitude_grid(48000.0)[-1] == 48000.0
    assert era5.default_altitude_grid(48123.0)[60] == 30000.0
