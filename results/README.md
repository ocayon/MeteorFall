# Results of the Five Falls

Written by `scripts/readme_figures.py` from `results/<fall>/summary.json`; each folder is the output of
`python scripts/analyse.py <fall>` (1000 Monte Carlo falls, 10 000 orbit clones, ERA5 winds, terrain). The
inputs of each fall and their sources are in [data/](../data/README.md) and [docs/sources.md](../docs/sources.md);
how to read the numbers, and the known gaps, in [docs/status.md](../docs/status.md).

![The five strewn fields against the meteorites found](../docs/figures/readme_falls.png)

| Fall | Meteorite | Strewn field from | Finds | Runs with a stone at a find | Orbit against the published one | Reference |
|---|---|---|---|---|---|---|
| [Košice (Slovakia) 2010](#kosice-2010) | H5 | full flight | 76 | 37 % | a, e, i, ω within 0.1σ; Ω +0.006° | Borovička et al. (2013), Tóth et al. (2015) |
| [Saint-Pierre-le-Viger (France) 2023](#saint-pierre-le-viger-2023) | L5-6 | dark flight from release | 93 | 14 % | a, e, i, ω within 0.9σ; Ω -0.086° | Egal et al. (2025) |
| [Hamburg (Michigan) 2018](#hamburg-2018) | H4 | full flight | 22 | 20 % | a, e, i, ω within 0.1σ; Ω -0.008° | Brown et al. (2019) |
| [Žďár nad Sázavou (Czech Republic) 2014](#zdar-nad-sazavou-2014) | L3.9 | full flight | 3 | 10 % | a, e, i, ω within 1.1σ; Ω +0.004° | Spurný et al. (2020) |
| [Novo Mesto (Slovenia) 2020](#novo-mesto-2020) | L5 | dark flight from release | 3 | 17 % | a, e, i, ω within 2.0σ; Ω -0.014° | Vida et al. (2026) |

"Runs with a stone at a find" is the share of the 1000 runs that put a model stone of any mass within 250 m of a
find of 1 g or more, averaged over the finds. It replaces the count of finds covered in some run: with the wind
error drawn per run (#4) the runs together reach every find, so that count no longer separates a good field
from a bad one.
The orbit column gives the largest offset of a, e, i and ω from the published orbit, in sigmas of the model's orbit
clones and the published orbit added in quadrature, and the offset of the node Ω,
which the published orbits know to better than 0.001° ([status.md](../docs/status.md)).

Each folder holds `report.md` (the report), `figures/`, `results.npz` (every stone of every run, the inputs
drawn per run, the orbit clones) and `summary.json` (the key numbers).

## The Falls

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

### Žďár nad Sázavou (Czech Republic) 2014 <a id="zdar-nad-sazavou-2014"></a>

L3.9 chondrite fall of 2014-12-09, 16:16:45.6-54.8 UTC, Bohemian-Moravian Highlands, Czech Republic. Photographed by 10 cameras of the Czech part of the European Fireball Network, with radiometric light curves; a long (170.5 km), shallow (25.7 deg) trajectory with a break-up and a change of direction at 36 km. Three stones (87 g) recovered.

**[Report](zdar_nad_sazavou_2014/report.md)** · [atmospheric flight](zdar_nad_sazavou_2014/figures/atmospheric_trajectory.png) · [orbit](zdar_nad_sazavou_2014/figures/heliocentric_orbit.png) · [source region](zdar_nad_sazavou_2014/figures/source_region.png) · [orbit uncertainty](zdar_nad_sazavou_2014/figures/orbit_uncertainty.png) · [animation](zdar_nad_sazavou_2014/figures/approach.gif)

- Model: meteoroid 'published', ERA5 wind, terrain, 1000 runs with sampled inputs.
- On the ground per run: 155 stones of 1 g or more, 2.0 kg in all.
- Finds of 1 g or more: 3; runs with a model stone within 250 m of a find: 10 % on average.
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

## Fireball Screen

[`screening/`](screening/) holds the screen of the CNEOS fireballs for possible meteorite falls
([docs/screening.md](../docs/screening.md)).
