"""Novo Mesto (2020): MeteorFall's dark flight against the published one and the three finds.

An independent test of the dark flight, with no tuning: stones are released
at the published common release point (15.8 km, 3 km/s, Vida et al.,
submitted 2026) and flown through the published WRF wind profile.

1. Spheres: MeteorFall against the published endpoints of the same release
   (code-to-code check, same inputs).
2. Shape: the drag factor, relative to a sphere, that reproduces the published
   cones, and the factor each found stone needs to land where it was found.
   This is compared with the drag Hamburg's model uses for its fragments.
3. The same with ERA5 winds, and with the real terrain (AWS Terrain Tiles)
   instead of the flat 260 m ground of the published dark flight.

    python scripts/studies/novo_mesto_dark_flight.py
"""

import csv
from dataclasses import replace
import math

import numpy as np

import meteorfall as mf
from meteorfall.geodesy import lla_to_ecef

SPHERE_SHAPE_FACTOR = 1.209
"""A = projected area / volume^(2/3) of a sphere, (9 pi / 16)^(1/3)."""

GAMMA_HYPERSONIC = 0.58
"""Ceplecha's drag coefficient at Mach 4 (``meteorfall.dynamics.DRAG_GAMMA[-1]``)."""

DRAG_FACTORS = np.round(np.arange(0.5, 3.01, 0.05), 2)

SINGLE_STONE = mf.IntegrationSettings(min_fragment_mass_kg=1e-6)
"""Follow each stone to the ground even when ablation takes it below 1 g."""


def sphere_k(density_kg_m3: float) -> float:
    """K = Gamma A rho^(-2/3) of a sphere at Mach 4 [m^2 kg^(-2/3)]."""
    return GAMMA_HYPERSONIC * SPHERE_SHAPE_FACTOR * density_kg_m3 ** (-2.0 / 3.0)


def ground_distance_m(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    """Distance between two ground points (chord at zero height) [m]."""
    return float(np.linalg.norm(lla_to_ecef(lat1, lon1, 0.0) - lla_to_ecef(lat2, lon2, 0.0)))


def land(observation, properties, atmosphere, wind, mass_kg: float, drag_factor: float, terrain=None) -> tuple[float, float]:
    """Landing point of one unbroken stone of the given mass and drag factor (flat ground without terrain)."""
    body = replace(properties, mass_kg=mass_kg, shape_density_coefficient=properties.shape_density_coefficient * drag_factor)
    result = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(0), SINGLE_STONE, terrain=terrain)
    lat, lon = result.impact_points[0]
    return float(lat), float(lon)


def best_factor(observation, properties, atmosphere, wind, mass_kg, target_lat, target_lon, terrain=None) -> tuple[float, float]:
    """Drag factor (relative to a sphere) that lands the stone closest to a target, and that distance [m]."""
    distances = [
        ground_distance_m(*land(observation, properties, atmosphere, wind, mass_kg, f, terrain), target_lat, target_lon)
        for f in DRAG_FACTORS
    ]
    i = int(np.argmin(distances))
    return float(DRAG_FACTORS[i]), float(distances[i])


def main() -> None:
    release = mf.novo_mesto_2020_dark_flight_release()
    observation = release.observation()
    density = 3400.0
    properties = mf.MeteoroidProperties(
        mass_kg=1.0,
        shape_density_coefficient=sphere_k(density),
        ablation_coefficient=0.004e-6,
        bulk_density_kg_m3=density,
        strength_pa=math.inf,
        strength_scaling_exponent=0.25,
    )
    atmosphere = mf.AtmosphereTable.nrlmsise00(release.lat_deg, release.lon_deg, release.epoch_utc)
    data = mf.novo_mesto_2020_data_dir()
    terrain = mf.TerrainGrid.load(data / "terrain.npz")
    geoid_m = terrain.geoid_height_m  # the profiles are above mean sea level, the release above the ellipsoid (#16)
    winds = {"WRF": mf.profile_from_sounding(data / "wrf_wind_profile.txt", release.lat_deg, release.lon_deg)}
    era5_path = data / "era5_wind_subset_20200228.npz"
    if era5_path.exists():
        surface = mf.Era5SurfaceSubset.load(data / "era5_surface_20200228.npz")
        winds["ERA5"] = mf.profile_from_era5(mf.Era5WindSubset.load(era5_path), release.lat_deg, release.lon_deg,
                                             epoch_utc=release.epoch_utc, surface=surface)  # fmt: skip
    winds = {label: profile.raised(geoid_m) for label, profile in winds.items()}
    wmpl = list(csv.DictReader(line for line in data.joinpath("wmpl_common_release_endpoints.csv").open(encoding="utf-8")
                               if not line.startswith("#")))  # fmt: skip
    finds = mf.novo_mesto_2020_recoveries()
    hamburg_factor = mf.hamburg_2018_calibrated().shape_density_coefficient / sphere_k(3400.0)
    print(f"Sphere K = {sphere_k(density):.5f}; Hamburg's fitted K (0.0046) is {hamburg_factor:.2f} times a sphere's\n")

    wind = winds["WRF"]
    print("1. Spheres, WRF wind: MeteorFall against the published dark flight (same release)")
    print("| Mass | MeteorFall-published distance [m] | Published clone spread (2.5-97.5 %) [m] |")
    print("|---|---|---|")
    for row in (r for r in wmpl if r["shape"] == "sphere"):
        mass = float(row["mass_kg"])
        lat, lon = land(observation, properties, atmosphere, wind, mass, 1.0)
        target_lat, target_lon = float(row["nominal_latitude_deg"]), float(row["nominal_longitude_deg"])
        spread = ground_distance_m(float(row["latitude_p02_5_deg"]), float(row["longitude_p02_5_deg"]),
                                   float(row["latitude_p97_5_deg"]), float(row["longitude_p97_5_deg"]))  # fmt: skip
        print(f"| {mass * 1e3:g} g | {ground_distance_m(lat, lon, target_lat, target_lon):.0f} | {spread:.0f} |")

    print("\n2. Drag factor relative to a sphere that reproduces the published cones (WRF wind)")
    print("| Mass | factor | remaining distance [m] |")
    print("|---|---|---|")
    for row in (r for r in wmpl if r["shape"] == "cone" and 0.001 <= float(r["mass_kg"]) <= 1.0):
        mass = float(row["mass_kg"])
        factor, distance = best_factor(observation, properties, atmosphere, wind, mass,
                                       float(row["nominal_latitude_deg"]), float(row["nominal_longitude_deg"]))  # fmt: skip
        print(f"| {mass * 1e3:g} g | {factor:.2f} | {distance:.0f} |")

    cases = [(f"{label} wind, flat ground", wind, None) for label, wind in winds.items()]
    cases += [(f"{label} wind, terrain", wind, terrain) for label, wind in winds.items()]
    for label, wind, ground in cases:
        print(f"\n3. Found stones, {label}: sphere landing point, and the drag factor that lands each stone at its find")
        print("| Stone | sphere: distance to find [m] | best factor (x sphere) | distance at best factor [m] |")
        print("|---|---|---|---|")
        for find in finds:
            lat, lon = land(observation, properties, atmosphere, wind, find.mass_kg, 1.0, ground)
            sphere_distance = ground_distance_m(lat, lon, find.lat_deg, find.lon_deg)
            factor, distance = best_factor(observation, properties, atmosphere, wind, find.mass_kg, find.lat_deg,
                                           find.lon_deg, ground)  # fmt: skip
            print(f"| {find.mass_kg * 1e3:.0f} g | {sphere_distance:.0f} | {factor:.2f} | {distance:.0f} |")


if __name__ == "__main__":
    main()
