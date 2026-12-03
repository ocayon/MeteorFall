"""Fetch and cache ERA5 winds for a fall, and compare them with the GFS profile.

Reads the ERA5 pressure-level fields in a small box around the site at the
two hours that bracket the event (ARCO-ERA5 on Google Cloud, with the
Copernicus CDS API as a fallback; see docs/wind.md), caches them and prints
the ERA5 profile. With --hamburg the subset is written to
data/hamburg_2018/era5_wind_subset_20180117.npz, and the profile is printed
next to the GFS profile used by the thesis, with the largest differences.

    python scripts/fetch_era5.py --hamburg
    python scripts/fetch_era5.py --time 2018-01-17T01:08:29 --lat 42.451 --lon -83.857
"""

import argparse
from datetime import datetime
from pathlib import Path
import time

import numpy as np

import meteorfall as mf
from meteorfall import era5
from meteorfall.geodesy import ecef_to_enu_vector

HAMBURG_ERA5 = mf.hamburg_2018_data_dir() / "era5_wind_subset_20180117.npz"
HAMBURG_GFS = mf.hamburg_2018_data_dir() / "gfs_wind_subset_20180117.npz"
TABLE_ALTITUDES_M = np.arange(0.0, 30000.0 + 1.0, 2000.0)
FINE_ALTITUDES_M = np.arange(0.0, 30000.0 + 1.0, 500.0)
PROFILE_GRID_M = np.arange(0.0, 31000.0 + 1.0, 500.0)  # one step above 30 km, so 30 km is inside the profile
LEVELS_HPA = (1000, 925, 850, 700, 500, 300, 250, 200, 100, 50, 20, 10)


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--hamburg", action="store_true", help="the Hamburg (2018) fall; compare with GFS")
    parser.add_argument("--time", help="event time, UTC, ISO format (e.g. 2018-01-17T01:08:29)")
    parser.add_argument("--lat", type=float, help="latitude of the site [deg]")
    parser.add_argument("--lon", type=float, help="longitude of the site [deg]")
    parser.add_argument("--box", type=float, default=1.0, help="half-width of the box [deg]")
    parser.add_argument("--source", choices=("auto", "arco", "cds"), default="auto", help="data source")
    parser.add_argument("--cache-dir", type=Path, default=era5.DEFAULT_CACHE_DIR, help="cache directory")
    parser.add_argument("--output", type=Path, help="also save the subset here (default with --hamburg)")
    parser.add_argument("--refresh", action="store_true", help="fetch again even if cached")
    args = parser.parse_args()
    if not args.hamburg and None in (args.time, args.lat, args.lon):
        parser.error("give --hamburg, or --time, --lat and --lon")
    return args


def horizontal_wind(profile: mf.WindProfile, altitudes_m: np.ndarray, lat_deg: float, lon_deg: float) -> np.ndarray:
    """East, north and up wind [m/s] at each altitude, shape (n, 3)."""
    return np.array([ecef_to_enu_vector(np.array(profile.velocity_at(z)), lat_deg, lon_deg) for z in altitudes_m])


def us76_height_of_pressure(pressure_pa: float) -> float:
    """Geometric height [m] of a pressure in the US Standard Atmosphere 1976 (as the GFS profile uses)."""
    heights = np.arange(0.0, 60000.0 + 1.0, 10.0)
    log_pressure = np.log([mf.us76_pressure(z) for z in heights])
    return float(np.interp(np.log(pressure_pa), log_pressure[::-1], heights[::-1]))


def print_level_heights(column: era5.Era5Column) -> None:
    print("| Level [hPa] | ERA5 height [m] | US76 height [m] | ERA5 - US76 [m] | T [K] |")
    print("|---|---|---|---|---|")
    for level in LEVELS_HPA:
        k = int(np.flatnonzero(np.isclose(column.pressure_pa, level * 100.0))[0])
        us76 = us76_height_of_pressure(level * 100.0)
        print(f"| {level} | {column.height_m[k]:.0f} | {us76:.0f} | {column.height_m[k] - us76:+.0f} "
              f"| {column.temperature_k[k]:.1f} |")


def largest_differences(label: str, altitudes_m: np.ndarray, first: np.ndarray, second: np.ndarray) -> None:
    """Print the largest horizontal vector differences ``first - second`` in two height bands."""
    difference = first[:, :2] - second[:, :2]
    magnitude = np.hypot(*difference.T)
    for low, high in ((altitudes_m[0], 30000.0), (5000.0, 15000.0)):
        band = (altitudes_m >= low) & (altitudes_m <= high)
        k = np.flatnonzero(band)[np.argmax(magnitude[band])]
        rms = np.sqrt(np.mean(magnitude[band] ** 2))
        print(f"{label}, {low / 1e3:g}-{high / 1e3:g} km: max |dV| = {magnitude[k]:.1f} m/s "
              f"at {altitudes_m[k] / 1e3:.1f} km (dE {difference[k, 0]:+.1f}, dN {difference[k, 1]:+.1f}), "
              f"rms {rms:.1f} m/s")


def main() -> None:
    args = parse_arguments()
    if args.hamburg:
        observation = mf.hamburg_2018()
        epoch, lat, lon = observation.epoch_utc, observation.end_lat_deg, observation.end_lon_deg
        output = args.output or HAMBURG_ERA5
    else:
        epoch, lat, lon, output = datetime.fromisoformat(args.time), args.lat, args.lon, args.output

    if output is not None and output.exists() and not args.refresh:
        subset = era5.Era5WindSubset.load(output)
        print(f"Loaded {output}")
    else:
        start = time.perf_counter()
        subset = era5.fetch_era5(lat, lon, epoch, args.box, args.cache_dir, args.source, args.refresh)
        cached = era5.cache_path(args.cache_dir, lat, lon, epoch, args.box)
        print(f"ERA5 ready in {time.perf_counter() - start:.0f} s, cached as {cached}")
        if output is not None:
            output.parent.mkdir(parents=True, exist_ok=True)
            subset.save(output)
            print(f"Wrote {output} ({output.stat().st_size / 1e3:.0f} kB)")
    print(f"Source: {subset.source}")
    print(f"Hours: {subset.time_utc[0]} and {subset.time_utc[1]} UTC, event {subset.epoch_utc} UTC")
    print(f"Box: lat {subset.lat_deg[0]:.2f}..{subset.lat_deg[-1]:.2f}, "
          f"lon {subset.lon_deg[0]:.2f}..{subset.lon_deg[-1]:.2f} deg, {subset.pressure_pa.size} levels")
    print(f"Attribution: {subset.attribution}\n")

    column = subset.column(lat, lon)
    print_level_heights(column)
    print()
    era5_profile = era5.profile_from_era5(subset, lat, lon, altitude_m=PROFILE_GRID_M)
    era5_table = horizontal_wind(era5_profile, TABLE_ALTITUDES_M, lat, lon)

    if not args.hamburg:
        print("| Altitude [km] | East [m/s] | North [m/s] | Up [m/s] |")
        print("|---|---|---|---|")
        for z, (east, north, up) in zip(TABLE_ALTITUDES_M, era5_table, strict=True):
            print(f"| {z / 1e3:.0f} | {east:.1f} | {north:.1f} | {up:+.3f} |")
        return

    gfs = mf.GfsWindSubset.load(HAMBURG_GFS)
    gfs_profile = mf.profile_from_gfs(gfs, lat, lon, altitude_m=PROFILE_GRID_M)
    gfs_table = horizontal_wind(gfs_profile, TABLE_ALTITUDES_M, lat, lon)
    print(f"ERA5 (interpolated between {subset.time_utc[0]} and {subset.time_utc[1]}) and GFS 0.5 deg "
          f"(00 and 06 UT, US76 heights) at {lat:.3f} N, {lon:.3f} E. GFS is zero below 1000 hPa (0 km).\n")
    print("| Altitude [km] | ERA5 E | ERA5 N | GFS E | GFS N | dE | dN | abs(dV) |")
    print("|---|---|---|---|---|---|---|---|")
    for z, (e5, n5, _), (eg, ng, _) in zip(TABLE_ALTITUDES_M, era5_table, gfs_table, strict=True):
        print(f"| {z / 1e3:.0f} | {e5:.1f} | {n5:.1f} | {eg:.1f} | {ng:.1f} | {e5 - eg:+.1f} | {n5 - ng:+.1f} "
              f"| {np.hypot(e5 - eg, n5 - ng):.1f} |")
    print()

    above_ground = FINE_ALTITUDES_M >= 500.0  # GFS has no wind below 1000 hPa
    altitudes = FINE_ALTITUDES_M[above_ground]
    era5_fine = horizontal_wind(era5_profile, altitudes, lat, lon)
    gfs_fine = horizontal_wind(gfs_profile, altitudes, lat, lon)
    largest_differences("ERA5 - GFS", altitudes, era5_fine, gfs_fine)
    first_hour, second_hour = (
        era5.profile_from_era5(subset, lat, lon, PROFILE_GRID_M, hour.item()) for hour in subset.time_utc
    )
    largest_differences(
        "ERA5 02 UT - 01 UT",
        altitudes,
        horizontal_wind(second_hour, altitudes, lat, lon),
        horizontal_wind(first_hour, altitudes, lat, lon),
    )
    print(f"Upward wind 0.5-30 km: ERA5 {era5_fine[:, 2].min():+.3f} to {era5_fine[:, 2].max():+.3f} m/s, "
          f"GFS {gfs_fine[:, 2].min():+.3f} to {gfs_fine[:, 2].max():+.3f} m/s")


if __name__ == "__main__":
    main()
