# Results of the Falls

Written by `scripts/readme_figures.py` from `results/<fall>/summary.json`; each folder is the output of
`python scripts/analyse.py <fall>` (1000 Monte Carlo falls, 10 000 orbit clones, ERA5 winds, terrain). The
inputs of each fall and their sources are in [data/](../data/README.md) and [docs/sources.md](../docs/sources.md);
how to read the numbers, and the known gaps, in [docs/status.md](../docs/status.md).

![The strewn fields against the meteorites found](../docs/figures/readme_falls.png)

| Fall | Meteorite | Set | Strewn field from | Finds | Runs with a stone at a find | Orbit against the published one | Reference |
|---|---|---|---|---|---|---|---|
| [Almahata Sitta (Sudan) 2008](#almahata-sitta-2008) | ureilite | after the freeze | full flight | 567 | 19 % | a, e, i, ω within 34.5σ; Ω -0.104° | Shaddad et al. (2010), Farnocchia et al. (2017) |
| [Košice (Slovakia) 2010](#kosice-2010) | H5 | development | full flight | 76 | 37 % | a, e, i, ω within 0.1σ; Ω +0.006° | Borovička et al. (2013), Tóth et al. (2015) |
| [Saint-Pierre-le-Viger (France) 2023](#saint-pierre-le-viger-2023) | L5-6 | development | dark flight from release | 93 | 14 % | a, e, i, ω within 0.9σ; Ω -0.086° | Egal et al. (2025) |
| [Hamburg (Michigan) 2018](#hamburg-2018) | H4 | development | full flight | 22 | 20 % | a, e, i, ω within 0.1σ; Ω -0.008° | Brown et al. (2019) |
| [Motopi Pan (Botswana) 2018](#motopi-pan-2018) | howardite | after the freeze | full flight | 20 | 0.3 % | a, e, i, ω within 1.1σ; Ω +0.003° | Jenniskens et al. (2021) |
| [Winchcombe (UK) 2021](#winchcombe-2021) | CM2 | after the freeze | full flight | 10 | 4.3 % | a, e, i, ω within 5.0σ; Ω +0.161° | McMullan et al. (2024), Russell et al. (2023) |
| [Žďár nad Sázavou (Czech Republic) 2014](#zdar-nad-sazavou-2014) | L3.9 | development | full flight | 3 | 9.6 % | a, e, i, ω within 1.1σ; Ω +0.004° | Spurný et al. (2020) |
| [Novo Mesto (Slovenia) 2020](#novo-mesto-2020) | L5 | development | dark flight from release | 3 | 17 % | a, e, i, ω within 2.0σ; Ω -0.014° | Vida et al. (2026) |
| [Murrili (South Australia) 2015](#murrili-2015) | H5 | after the freeze | full flight | 1 | 30 % | a, e, i, ω within 0.2σ; Ω -0.070° | Sansom et al. (2020), Towner et al. (2022) |

"Development" falls were used while the model was built; the falls "after the freeze" were added once it was
frozen (tag `freeze-2026-12`), with no input chosen by looking at where the meteorites lie.
"Runs with a stone at a find" is the share of the 1000 runs that put a model stone of any mass within 250 m of a
find of 1 g or more, averaged over the finds. It replaces the count of finds covered in some run: with the wind
error drawn per run (#4) the runs together reach every find of the development falls and 70–100 % of the others,
so that count hardly separates a good field from a bad one.
The orbit column gives the largest offset of a, e, i and ω from the published orbit, in sigmas of the model's orbit
clones and the published orbit added in quadrature, and the offset of the node Ω,
which the published orbits know to 0.003° or better ([status.md](../docs/status.md)). Almahata Sitta's trajectory
is the asteroid's telescopic path, so its orbit clones hardly spread: offsets of 0.002 AU in a and 0.2° in ω
read as 34σ ([docs/almahata_sitta.md](../docs/almahata_sitta.md#orbit)).

Each folder holds `report.md` (the report), `figures/`, `results.npz` (every stone of every run, the inputs
drawn per run, the orbit clones) and `summary.json` (the key numbers).

## The Falls

### Almahata Sitta (Sudan) 2008 <a id="almahata-sitta-2008"></a>

Anomalous polymict ureilite fall of 2008-10-07, 02:45:30 UTC (100 km), Nubian Desert, northern Sudan, from asteroid 2008 TC3, discovered 20 h before impact: the first asteroid observed in space before it hit the Earth. No ground camera saw the fireball: the trajectory is the asteroid's drag-free approach path from 883 astrometric observations (JPL solution 18). A body of about 83 t at 12.4 km/s on a shallow 20.8 deg path began to break up at 46-42 km (0.2-0.3 MPa), disrupted at 37.5 km (the brightest flash seen by Meteosat 8) and ended at about 33 km. More than 600 meteorites (0.2-379 g, 10.7 kg) were found over 30 x 7 km, about 1.8 km south of the calculated path. The model flies the body with three fragmentation events at the published heights; the share of mass that became stones is not published per event and is set from the paper's total fallen mass (assumption, see meteoroid.source).

Added after the model freeze and run without tuning: [docs/almahata_sitta.md](../docs/almahata_sitta.md).

**[Report](almahata_sitta_2008/report.md)** · [atmospheric flight](almahata_sitta_2008/figures/atmospheric_trajectory.png) · [orbit](almahata_sitta_2008/figures/heliocentric_orbit.png) · [source region](almahata_sitta_2008/figures/source_region.png) · [orbit uncertainty](almahata_sitta_2008/figures/orbit_uncertainty.png) · [animation](almahata_sitta_2008/figures/approach.gif)

- Model: meteoroid 'published_events', ERA5 wind, terrain, 1000 runs with sampled inputs.
- On the ground per run: 80 stones of 1 g or more, 28.2 kg in all.
- Finds of 1 g or more: 567; runs with a model stone within 250 m of a find: 19 % on average.
- Orbit: Apollo, a = 1.264 AU, e = 0.281, i = 2.30°; largest offset from Shaddad et al. (2010), Farnocchia et al. (2017) in a, e, i, ω: 34.5σ (largest in ω).

![Strewn field of Almahata Sitta (Sudan) 2008: model stones against the finds](almahata_sitta_2008/figures/strewn_field.png)

### Košice (Slovakia) 2010 <a id="kosice-2010"></a>

H5 chondrite fall of 2010-02-28, 22:24:47 UTC, near Košice, eastern Slovakia, under cloud. Trajectory from three casual security-camera videos in Hungary, light curve from European Fireball Network radiometers; a 3500 kg meteoroid that fragmented heavily under 1-6 MPa. 218 meteorites (11.3 kg) found over 5 x 3 km, 78 of them catalogued with positions and masses.

**[Report](kosice_2010/report.md)** · [atmospheric flight](kosice_2010/figures/atmospheric_trajectory.png) · [orbit](kosice_2010/figures/heliocentric_orbit.png) · [source region](kosice_2010/figures/source_region.png) · [orbit uncertainty](kosice_2010/figures/orbit_uncertainty.png) · [animation](kosice_2010/figures/approach.gif)

- Model: meteoroid 'published', ERA5 wind, terrain, 1000 runs with sampled inputs.
- On the ground per run: 77 stones of 1 g or more, 10.2 kg in all.
- Finds of 1 g or more: 76; runs with a model stone within 250 m of a find: 37 % on average.
- Orbit: Apollo, a = 2.711 AU, e = 0.647, i = 2.01°; largest offset from Borovička et al. (2013), Tóth et al. (2015) in a, e, i, ω: 0.1σ (largest in i).

![Strewn field of Košice (Slovakia) 2010: model stones against the finds](kosice_2010/figures/strewn_field.png)

### Saint-Pierre-le-Viger (France) 2023 <a id="saint-pierre-le-viger-2023"></a>

L5-6 chondrite fall of 2023-02-13, 02:59 UTC, Seine-Maritime, Normandy, from asteroid 2023 CX1, discovered 6.7 h before impact. Two-segment video trajectory (the direction changes at the double flare at 29.4/28.1 km, about 4 MPa), telescopic orbit, about 100 finds (1.3-1.4 kg) along 8 km. No fragmentation model in the case: stones are released from the two published dark-flight release points (end of the luminous flight, main flare).

**[Report](saint_pierre_le_viger_2023/report.md)** · [atmospheric flight](saint_pierre_le_viger_2023/figures/atmospheric_trajectory.png) · [orbit](saint_pierre_le_viger_2023/figures/heliocentric_orbit.png) · [source region](saint_pierre_le_viger_2023/figures/source_region.png) · [orbit uncertainty](saint_pierre_le_viger_2023/figures/orbit_uncertainty.png) · [animation](saint_pierre_le_viger_2023/figures/approach.gif)

- Model: 80 stones per run from 2 published release points, ERA5 wind, terrain, 1000 runs.
- On the ground per run: 80 stones of 1 g or more, 58.1 kg in all.
- Finds of 1 g or more: 93; runs with a model stone within 250 m of a find: 14 % on average.
- Orbit: Apollo, a = 1.635 AU, e = 0.437, i = 3.43°; largest offset from Egal et al. (2025) in a, e, i, ω: 0.9σ (largest in ω).

![Strewn field of Saint-Pierre-le-Viger (France) 2023: model stones against the finds](saint_pierre_le_viger_2023/figures/strewn_field.png)

### Hamburg (Michigan) 2018 <a id="hamburg-2018"></a>

H4 chondrite fall of 2018-01-17, 01:08 UTC, Livingston County, Michigan. Video trajectory, two flares, 26 documented recoveries.

**[Report](hamburg_2018/report.md)** · [atmospheric flight](hamburg_2018/figures/atmospheric_trajectory.png) · [orbit](hamburg_2018/figures/heliocentric_orbit.png) · [source region](hamburg_2018/figures/source_region.png) · [orbit uncertainty](hamburg_2018/figures/orbit_uncertainty.png) · [animation](hamburg_2018/figures/approach.gif)

- Model: meteoroid 'calibrated', ERA5 wind, terrain, 1000 runs with sampled inputs.
- On the ground per run: 78 stones of 1 g or more, 2.1 kg in all.
- Finds of 1 g or more: 22; runs with a model stone within 250 m of a find: 20 % on average.
- Orbit: Apollo, a = 2.725 AU, e = 0.660, i = 0.60°; largest offset from Brown et al. (2019) in a, e, i, ω: 0.1σ (largest in e).

![Strewn field of Hamburg (Michigan) 2018: model stones against the finds](hamburg_2018/figures/strewn_field.png)

### Motopi Pan (Botswana) 2018 <a id="motopi-pan-2018"></a>

Howardite fall of 2018-06-02, 16:44 UTC, Central Kalahari Game Reserve, Botswana, from asteroid 2018 LA, discovered about 8 h before impact: the second asteroid seen in space before it fell on land. The fireball was filmed only by distant security cameras, which located its single bright flare (peak about -23 mag) at 27.8 +- 0.9 km; fragments were seen to continue below it. The trajectory is the asteroid's drag-free path of JPL solution 8 (Table 4), fitted to the telescopic astrometry with the video flare position and the satellite time as constraints. 23 meteorites (0.5-18 g, 122 g) were recovered over about 7 km. No fragmentation model is published: the headline variant breaks the body in one terminal event at the published flare height, with the share of mass that becomes stones assumed (0.1-10 %); the alternative variant runs the model's default cascade from the dynamic pressure at the flare. Out-of-sample case, added after the freeze (tag freeze-2026-12); nothing was chosen from the finds.

Added after the model freeze and run without tuning: [docs/motopi_pan.md](../docs/motopi_pan.md).

**[Report](motopi_pan_2018/report.md)** · [atmospheric flight](motopi_pan_2018/figures/atmospheric_trajectory.png) · [orbit](motopi_pan_2018/figures/heliocentric_orbit.png) · [source region](motopi_pan_2018/figures/source_region.png) · [orbit uncertainty](motopi_pan_2018/figures/orbit_uncertainty.png) · [animation](motopi_pan_2018/figures/approach.gif)

- Model: meteoroid 'published_flare', ERA5 wind, terrain, 1000 runs with sampled inputs.
- On the ground per run: 40 stones of 1 g or more, 181.8 kg in all.
- Finds of 1 g or more: 20; runs with a model stone within 250 m of a find: 0.3 % on average.
- Orbit: Apollo, a = 1.374 AU, e = 0.430, i = 4.28°; largest offset from Jenniskens et al. (2021) in a, e, i, ω: 1.1σ (largest in i).

![Strewn field of Motopi Pan (Botswana) 2018: model stones against the finds](motopi_pan_2018/figures/strewn_field.png)

### Winchcombe (UK) 2021 <a id="winchcombe-2021"></a>

CM2 carbonaceous chondrite fall of 2021-02-28, 21:54:15.88 UTC, over Gloucestershire, UK. Seen by 16 cameras of five UK networks (seven used in the trajectory); 13.9 km/s at 41.9 deg slope from 90.6 km to 27.6 km. A 12.5 kg meteoroid that lost most of its mass in eroding fragments at 0.08-0.1 MPa and peaked at 0.59 MPa near 35 km. 602 g recovered at ten sites over an 8.5 km x 0.6 km east-west strip.

Added after the model freeze and run without tuning: [docs/winchcombe.md](../docs/winchcombe.md).

**[Report](winchcombe_2021/report.md)** · [atmospheric flight](winchcombe_2021/figures/atmospheric_trajectory.png) · [orbit](winchcombe_2021/figures/heliocentric_orbit.png) · [source region](winchcombe_2021/figures/source_region.png) · [orbit uncertainty](winchcombe_2021/figures/orbit_uncertainty.png) · [animation](winchcombe_2021/figures/approach.gif)

- Model: meteoroid 'published', ERA5 wind, terrain, 1000 runs with sampled inputs.
- On the ground per run: 5 stones of 1 g or more, 0.5 kg in all.
- Finds of 1 g or more: 10; runs with a model stone within 250 m of a find: 4.3 % on average.
- Orbit: Apollo, a = 2.585 AU, e = 0.618, i = 0.46°; largest offset from McMullan et al. (2024), Russell et al. (2023) in a, e, i, ω: 5.0σ (largest in ω).

![Strewn field of Winchcombe (UK) 2021: model stones against the finds](winchcombe_2021/figures/strewn_field.png)

### Žďár nad Sázavou (Czech Republic) 2014 <a id="zdar-nad-sazavou-2014"></a>

L3.9 chondrite fall of 2014-12-09, 16:16:45.6-54.8 UTC, Bohemian-Moravian Highlands, Czech Republic. Photographed by 10 cameras of the Czech part of the European Fireball Network, with radiometric light curves; a long (170.5 km), shallow (25.7 deg) trajectory with a break-up and a change of direction at 36 km. Three stones (87 g) recovered.

**[Report](zdar_nad_sazavou_2014/report.md)** · [atmospheric flight](zdar_nad_sazavou_2014/figures/atmospheric_trajectory.png) · [orbit](zdar_nad_sazavou_2014/figures/heliocentric_orbit.png) · [source region](zdar_nad_sazavou_2014/figures/source_region.png) · [orbit uncertainty](zdar_nad_sazavou_2014/figures/orbit_uncertainty.png) · [animation](zdar_nad_sazavou_2014/figures/approach.gif)

- Model: meteoroid 'published', ERA5 wind, terrain, 1000 runs with sampled inputs.
- On the ground per run: 155 stones of 1 g or more, 2.0 kg in all.
- Finds of 1 g or more: 3; runs with a model stone within 250 m of a find: 9.6 % on average.
- Orbit: Apollo, a = 2.094 AU, e = 0.679, i = 2.80°; largest offset from Spurný et al. (2020) in a, e, i, ω: 1.1σ (largest in ω).

![Strewn field of Žďár nad Sázavou (Czech Republic) 2014: model stones against the finds](zdar_nad_sazavou_2014/figures/strewn_field.png)

### Novo Mesto (Slovenia) 2020 <a id="novo-mesto-2020"></a>

L5 chondrite fall of 2020-02-28, 09:30 UTC, south-eastern Slovenia, in daylight. Trajectory from casual videos, three recovered stones. Used here as an independent test of the dark flight.

**[Report](novo_mesto_2020/report.md)** · [atmospheric flight](novo_mesto_2020/figures/atmospheric_trajectory.png) · [orbit](novo_mesto_2020/figures/heliocentric_orbit.png) · [source region](novo_mesto_2020/figures/source_region.png) · [orbit uncertainty](novo_mesto_2020/figures/orbit_uncertainty.png) · [animation](novo_mesto_2020/figures/approach.gif)

- Model: 43 stones per run from 4 published release points, ERA5 wind, terrain, 1000 runs.
- On the ground per run: 43 stones of 1 g or more, 43.1 kg in all.
- Finds of 1 g or more: 3; runs with a model stone within 250 m of a find: 17 % on average.
- Orbit: Apollo, a = 1.462 AU, e = 0.610, i = 8.72°; largest offset from Vida et al. (2026) in a, e, i, ω: 2.0σ (largest in ω).

![Strewn field of Novo Mesto (Slovenia) 2020: model stones against the finds](novo_mesto_2020/figures/strewn_field.png)

### Murrili (South Australia) 2015 <a id="murrili-2015"></a>

H5 chondrite fall of 2015-11-27, 10:43:45.5 UTC, over Kati Thanda-Lake Eyre South. Ten Desert Fireball Network cameras; steep (68.5 deg) and deep (85 to 18 km) flight, slowing from 13.68 to 3.28 km/s; no evidence of major fragmentation. One meteorite of 1.68 kg was dug from 42 cm of lake mud on 2015-12-31.

Added after the model freeze and run without tuning: [docs/murrili.md](../docs/murrili.md).

**[Report](murrili_2015/report.md)** · [atmospheric flight](murrili_2015/figures/atmospheric_trajectory.png) · [orbit](murrili_2015/figures/heliocentric_orbit.png) · [source region](murrili_2015/figures/source_region.png) · [orbit uncertainty](murrili_2015/figures/orbit_uncertainty.png) · [animation](murrili_2015/figures/approach.gif)

- Model: meteoroid 'dfn_single_body', ERA5 wind, terrain, 1000 runs with sampled inputs.
- On the ground per run: 1 stones of 1 g or more, 9.7 kg in all.
- Finds of 1 g or more: 1; runs with a model stone within 250 m of a find: 30 % on average.
- Orbit: Apollo, a = 2.517 AU, e = 0.609, i = 3.34°; largest offset from Sansom et al. (2020), Towner et al. (2022) in a, e, i, ω: 0.2σ (largest in i).

![Strewn field of Murrili (South Australia) 2015: model stones against the finds](murrili_2015/figures/strewn_field.png)

## Fireball Screen

[`screening/`](screening/) holds the screen of the CNEOS fireballs for possible meteorite falls
([docs/screening.md](../docs/screening.md)).
