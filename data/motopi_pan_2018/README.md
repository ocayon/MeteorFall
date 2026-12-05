# Motopi Pan (2018 LA) data

Values transcribed from:

> Jenniskens, P., et al. (2021). The impact and recovery of asteroid 2018 LA. *Meteoritics & Planetary Science* 56, 844–893. doi:[10.1111/maps.13653](https://doi.org/10.1111/maps.13653). Preprint [arXiv:2105.05997](https://arxiv.org/abs/2105.05997), the version read here.

> JPL Horizons and SBDB, asteroid 2018 LA, orbit solution JPL#8 (read 2026-12-05).

Only numbers (facts) are taken from the paper; no text, figures or tables are copied as such, and the PDF is not part of this folder. Cite the paper when using these data.

This is an out-of-sample fall, added after the model freeze (tag `freeze-2026-12`). No input was chosen by looking at the finds. The result is in [docs/motopi_pan.md](../../docs/motopi_pan.md).

## What Came from Where

| File / block | Source | Content |
|---|---|---|
| `recovered_meteorites.csv` | Jenniskens et al. (2021), Table 7 | MP number, date, latitude, longitude (WGS84) and mass of the 23 finds. Finder names, affiliations, find times and altitudes are omitted |
| `observation` (start, epoch, speed) | Table 4 (JPL solution 8) | Drag-free path of the asteroid at 100 km: 16:44:01.59 UTC, 21.378885° S, 24.772478° E, 16.999 km/s relative to the atmosphere |
| `observation.radiant` | Tables 4 and 6 | Radiant azimuth 95.19° (from north), elevation 25.14°, at the 100 km point |
| `observation.end` | Computed here | The point at 27.8 km on the straight line from the 100 km point along that radiant (below) |
| `trajectory_uncertainty` | Table 6 | 1σ: 0.01° in azimuth and elevation, 1 m/s in speed |
| `reference_orbit` | JPL Horizons (JPL#8) at 2018-05-03.0 TDB; sigmas from JPL SBDB | Pre-encounter osculating elements (below) |
| `meteoroid` | Text of the paper (flare height, size, mass); `data/materials.json` | 5,700 kg; howardite class density and ablation; the flare at 27.8 ± 0.9 km; stone fractions assumed (below) |
| `material` | Abstract, Results, Discussion | Class, measured density of MP-01, size estimates |
| `era5_*.npz`, `terrain.npz` | Fetched by `scripts/analyse.py` | See the last section |

## Choices and Open Questions

- **No camera trajectory.** The fireball was filmed only by distant security cameras (Maun, Rakops, Ghanzi, Gaborone, Ottosdal; 120–680 km away). The paper triangulates from them only the main flare: 23.287 ± 0.057° E, 21.251 ± 0.007° S, 27.8 ± 0.9 km (2σ), 16:44:11.5 ± 3.0 s UTC. Table 2 lists the video directions, but no begin or end points or speeds are derived from them. The trajectory of the case is therefore the asteroid's drag-free path of JPL solution 8 (Table 4). That path is itself a fit of the telescopic astrometry with the video flare position and the satellite time (16:44:12.0 ± 1.0 s) as constraints, so it is not independent of the videos.
- **End point computed.** As for Almahata Sitta, the end is the point at 27.8 km on the straight line from the published 100 km point along the published radiant (21.243566° S, 23.262954° E), not a point of the curved path in Table 4. The start is then the published 100 km point. In calm air the integrated flight of the unbroken body passes within 10 m of Table 4 at 60, 50, 40, 30 and 20 km. It reaches 27.98 km 20 m from the JPL position at that height. The along-track error of that position (1σ footprint 2.14 × 0.34 km, Table 6 text) is not drawn, because MeteorFall does not vary the end point (issue #5).
- **Entry mass.** 5,700 kg, the value the paper adopts. It combines the absolute magnitude, an albedo of about 0.25, a density of about 2.85 g/cm³, an impact energy of about 0.2 kt, and the cosmogenic nuclides measured in the meteorites (which constrain radius × density). It is a pre-atmospheric estimate, not a total of the found masses. The Monte Carlo draws 0.6–2.5 times this mass: from 3.5 t (the paper's 133 cm for a V-type albedo, as a sphere of 2850 kg/m³) to 14.5 t (the upper infrasound estimate). The satellite energy (0.98 kt, about 28 t) is called overestimated in the paper and is not covered.
- **Density and ablation.** The howardite class defaults (2870 kg/m³, 5 × 10⁻⁹ s²/m²). The paper measured 2850 kg/m³ on MP-01; it is not used, because it was measured on a find.
- **Fragmentation: the flare is published, the stone fractions are not.** The headline variant `published_flare` breaks the body at the flare height (27.8 km, drawn ±0.9 km) in one terminal event. The share of the mass that survives as stones is not published. It is drawn wide, 0.1–10 % (dust fraction 0.90–0.999), around the catastrophic disruptions of other falls (Saint-Pierre-le-Viger lost about 98 % in one disruption at about 4 MPa; Egal et al. 2025). The number of stones (40) and their mass distribution (the default power law, s = 1) are assumptions too. They were set before any comparison with the finds. The alternative variant `default_cascade` uses no assumed fractions. It runs the model's default cascade of binary breakups, starting at the dynamic pressure the body meets at the flare height (6.34 MPa in calm air; 5.63–7.13 MPa for 28.7–26.9 km). The howardite class has no strength value, and the generic 1 MPa would break the body near 41 km. In 1000 runs this variant leaves 7.5 pieces and 2.0 t on the ground per run (largest 650 kg), and no find has a model stone within 250 m; it does not match the single bright disruption described in the paper (docs/motopi_pan.md).
- **Light curve.** Fig. 9 shows the calibrated light curve (peak about −23 mag), but no table is published. The release fit (`meteorfall.lightcurve_fit`, issue #1) could use it once the light curve is digitized with heights.
- **Reference orbit.** SBDB gives JPL#8 at 2018-06-02.0 TDB (as Table 6), 17 h before impact and after 2018 LA entered the Earth's Hill sphere (2018-06-01 07:27 TDB). By then the Earth's pull had already changed a by 0.0027 AU. The case therefore compares with the Horizons elements at 2018-05-03.0 TDB. Between 2018-04-03 and 2018-05-03 these drift by 0.0011° in Ω and 0.0007° in ω. Only the SBDB epoch has sigmas, and they are formal. Moscati et al. (2026) refit the orbit with SkyMapper astrometry submitted to the MPC later; JPL Horizons still serves JPL#8.
- **Wind.** ERA5 at the flare time (16:44:11.74 UTC). The paper used the ECMWF model, with westerly along-track winds of about 40 m/s between 5 and 18 km and a 2 m/s ground wind from ENE at Maun.

## Finds

Table 7 lists 23 meteorites (0.51–17.92 g, 122.22 g in all), found on 2018-06-23 (MP-01) and 2018-10-09 to 10-12. All 23 have coordinates and masses and are imported. Table 8 prints other masses for five of them: MP-04 12.8 g (Table 7: 13.16), MP-06 8.4 (8.55), MP-09 5.42 (4.96), MP-17 5.49 (4.93) and MP-18 7.9 (0.90). Table 7, the table of the finds, is used.

Moscati et al. (2026) say 33 meteorites were recovered. The Meteoritical Bulletin entry may list more finds with positions, but its database refuses scripted requests (HTTP 403), so it was not read. Later finds need a manual download.

## ERA5 and Terrain

`era5_wind_subset_20180602T16.npz` and `era5_surface_20180602T16.npz` were fetched by `scripts/analyse.py` (ARCO-ERA5). Contains modified Copernicus Climate Change Service information 2026: ERA5 hourly data on pressure levels / on single levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6 and doi:10.24381/cds.adbb2d47), licensed under CC-BY 4.0. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

`terrain.npz`: ground heights above the WGS84 ellipsoid over 21.337–21.164° S, 23.138–23.580° E (the default box of `scripts/analyse.py`, which covers the finds), from the AWS Terrain Tiles plus the EGM96 geoid height (+17.68 m). Global GMTED2010 and SRTM terrain data courtesy of the U.S. Geological Survey; see [docs/terrain.md](../../docs/terrain.md) for the full attribution.
