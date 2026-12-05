# MeteorFall

**From a fireball in the sky to the meteorites on the ground, and back to where the meteoroid came from.**

MeteorFall is an open Python model of a meteoroid's flight through the atmosphere. From an observed fireball it
predicts where the meteorites lie (the strewn field), with the uncertainty from 1000 Monte Carlo falls, and
reconstructs the orbit the meteoroid had before it met the Earth and the part of the asteroid belt it most likely
came from. It is checked on nine meteorite falls against the meteorites that were actually found: five used while
the model was built, and four added after it was frozen.

<p align="center">
  <img src="docs/figures/readme_approach.gif" width="480" alt="Animation: the orbit of the Hamburg meteoroid, its approach to the Earth, the fall of its fragments, and the strewn field against the meteorites found">
</p>
<p align="center"><sub>
Hamburg (Michigan), 17 January 2018: the meteoroid's orbit, its approach past the Moon, the luminous and dark flight
of one model run, and 1000 model runs on the ground against the meteorites found (orange). Planets: JPL DE440s;
trajectory and finds: Brown et al. (2019).
</sub></p>

## What It Answers

| Question | What MeteorFall gives | Example |
|---|---|---|
| **Where did the meteorites land?** | The strewn field of 1000 falls with sampled inputs (trajectory, fragmentation, ERA5 wind) on the real terrain, sorted by mass, compared with the finds | [Košice report](results/kosice_2010/report.md) |
| **What happened in the atmosphere?** | Speed, mass and fragmentation along the flight; the light curve; releases of mass fitted to an observed light curve | [Novo Mesto light curve](docs/novo_mesto.md#light-curve) |
| **Where did it come from?** | The heliocentric orbit with 10 000 clones; NEO group, Tisserand parameter, asteroid-belt zone and resonances | [Hamburg orbit](results/hamburg_2018/report.md) |
| **Which fireballs may have dropped meteorites?** | A screen of the CNEOS fireballs, checked against satellite (GLM), radar (NEXRAD) and camera (GMN, UKMON) data | [Fireball screen](docs/screening.md) |

## Does It Work?

Nine falls with a trajectory, published fragmentation or release points, and recovered meteorites with their
positions and masses. The finds are not inputs of the model; they are only compared at the end. The first five
were used while the model was built. The model was then frozen (tag `freeze-2026-12`), and four more falls were
added without changing it or choosing any input by where the meteorites lie.

![Nine strewn fields: model stones against the meteorites found](docs/figures/readme_falls.png)

| Fall | Model from | Finds | Runs with a model stone at a find | Orbit against the published one | Full results |
|---|---|---|---|---|---|
| *Used while the model was built* | | | | | |
| Košice 2010 (H5) | 8 published fragmentation events | 76 | **37 %** | within 1.3σ | [report](results/kosice_2010/report.md) |
| Saint-Pierre-le-Viger 2023 (L5-6, asteroid 2023 CX1) | 2 published release points | 93 | **14 %** | within 1σ; node 0.09° off | [report](results/saint_pierre_le_viger_2023/report.md) |
| Hamburg 2018 (H4) | 3 events at the observed flare heights | 22 | **20 %** | within 1σ | [report](results/hamburg_2018/report.md) |
| Žďár nad Sázavou 2014 (L3.9) | 4 published fragmentation events | 3 | **9.6 %** | within 1.1σ | [report](results/zdar_nad_sazavou_2014/report.md) |
| Novo Mesto 2020 (L5) | 4 published release points | 3 | **17 %** | within 2σ; node 0.014° off | [report](results/novo_mesto_2020/report.md) |
| *Added after the freeze* | | | | | |
| Almahata Sitta 2008 (ureilite, asteroid 2008 TC3) | The asteroid's path; 3 events at the published heights | 567 | **19 %** | a 0.002 AU, ω 0.22°, node 0.10° off the telescopic orbit | [notes](docs/almahata_sitta.md) |
| Motopi Pan 2018 (howardite, asteroid 2018 LA) | 1 flare at the observed height; share of stones assumed | 20 | **0.3 %** | a within 0.0002 AU, i and ω within 0.005° of the telescopic orbit; node 0.003° off | [notes](docs/motopi_pan.md) |
| Winchcombe 2021 (CM2) | 11 published events: erosion, then 3 fragments at 34.9 km | 10 | **4.3 %** | a, e, i within 0.2σ; node and ω 0.16° off | [notes](docs/winchcombe.md) |
| Murrili 2015 (H5) | Published single body, no fragmentation | 1 | **30 %** | within 0.3σ; node 0.07° off | [notes](docs/murrili.md) |

Finds of 1 g or more. The fourth column is the share of the 1000 runs that put a model stone of any mass within
250 m of a find, averaged over the finds; the runs differ in wind, radiant, speed and fragmentation.
Orbit offsets are in the model's and the published uncertainties combined, or in AU and degrees where a
telescopic orbit is known far better than the model's spread. All nine falls, with every figure:
**[results/](results/README.md)**; how to read the numbers: [status.md](docs/status.md).

**What the four new falls show.** The model puts the stones in the right place more often than at the right mass.
Almahata Sitta's model field covers the 30 km strip of finds with the same centre and width, but at a find its
stones are 19 times the found mass: small fragments shed early brake on their own and land up-track, where
Jenniskens et al. (2022) have them ride in the asteroid's wake until it collapses
([#64](https://github.com/ocayon/MeteorFall/issues/64)). Murrili's single stone lands within 250 m of the find in
30 % of the runs, but it weighs about 10 kg against the 1.68 kg found: the published single-body parameters do not
reproduce the published deceleration. Where the paper does not say how much of the meteoroid survives as stones
(Motopi Pan, [#57](https://github.com/ocayon/MeteorFall/issues/57)) or the drag changes after a breakup
(Winchcombe's main mass lands 1.4 km short, [#55](https://github.com/ocayon/MeteorFall/issues/55)), few runs put a
stone at a find.

Independent checks:

- **Dark flight against the published one.** For the same release point and wind, MeteorFall's stones land within
  100–240 m of the dark flight published with the Novo Mesto data record (Vida et al. 2026; [novo_mesto.md](docs/novo_mesto.md)).
- **Light curve.** With the published fragmentation, Novo Mesto's light curve is reproduced to 0.5 mag below 50 km.
  With eroding fragments, MetSim's own light curve is reproduced to 0.2–0.25 mag at all heights.
  Fitted to the light curve alone, the releases of mass reproduce it to 0.28 mag rms ([novo_mesto.md](docs/novo_mesto.md#light-curve)).
- **The original code.** The Python port reproduces the thesis's MATLAB code before any fix
  ([reproduction.md](docs/reproduction.md)); every fix since is logged with its effect ([review.md](docs/review.md)).

What does not work yet, ranked, is in [status.md](docs/status.md#known-gaps-most-important-first). In short: where
the fragments leave the luminous flight decides the strewn field most and is the least known input (Hamburg's model
stones land about 3 km up-track of the finds); fragments thrown sideways at flares are not modelled; Žďár's
stones land about 6 km up-track of its finds since fragment drag is counted in sphere units
([#43](https://github.com/ocayon/MeteorFall/issues/43)); the stone masses of the new falls are discussed above.

## Who It Is For

- **Meteor and meteorite researchers and students.** The whole chain in one open, tested package: trajectory,
  fragmentation, dark flight with ERA5 winds and terrain, strewn field, orbit and source region. Every input is
  stored with its source, so a result can be traced back and repeated.
- **Anyone testing a dark-flight model.** The [nine falls](data/README.md) are a dataset of inputs and finds, in
  JSON and CSV, usable without MeteorFall.
- **Meteorite search teams.** MeteorFall analyses a fall once its trajectory is known. Output made for searching a
  fresh fall (forecast winds, KML/GPX) is planned ([#8](https://github.com/ocayon/MeteorFall/issues/8)); until then
  a strewn field here is a guide, not a search plan.
- **Teaching.** The reports and the animation walk from the Solar System to a single stone.

## Try It in Five Minutes

```bash
git clone https://github.com/ocayon/MeteorFall.git && cd MeteorFall
python -m venv venv
venv/Scripts/activate              # Windows; source venv/bin/activate elsewhere
pip install -e ".[era5]"
python scripts/analyse.py kosice_2010
```

The winds and terrain of the nine falls are in the repository, so this needs no account. Only the planetary
ephemeris (JPL DE440s) and the space-weather file of the atmosphere model are downloaded, once. It writes `results/kosice_2010/`:

- `report.md`: the fireball, the atmospheric flight, the strewn field against the finds, the orbit, the source
  region and the material, with every source;
- `figures/`: strewn field on the terrain, atmospheric flight, orbit, source region, orbit uncertainty, and the
  animation;
- `results.npz` (every stone of every run, the inputs drawn, the orbit clones) and `summary.json`.

`--quick` runs 4 falls instead of 1000, for a first check. The results of all nine falls are already in
[results/](results/README.md).

## Your Own Fireball: What You Need

A fall is a folder `data/<fall>/` with a `case.json`. The more you know, the more you get:

| You have | You get | Where to get it |
|---|---|---|
| **The trajectory**: begin and end points, speed, with errors | Orbit, NEO group, source region | A WMPL report, one row of the [Global Meteor Network](https://globalmeteornetwork.org/data/) summaries, a [UKMON](https://ukmeteors.co.uk) event, or a paper |
| + **the meteoroid**: mass and class, or fragmentation events, or published release points | Strewn field, compared with the finds | Fall papers; [material defaults by class](docs/materials.md); a fit to the light curve |
| + **a light curve** | Releases of mass fitted to it | Camera networks; [GLM](docs/screening.md) over the Americas |
| + **finds** (positions and masses) | The comparison at the finds | Papers, data records |
| Fetched for you | Winds, terrain, ephemeris | ERA5, AWS Terrain Tiles, JPL |

```bash
python scripts/import_wmpl.py <WMPL report> my_fall_2025 --title "My fall (Country) 2025"   # from a WMPL report
python scripts/import_wmpl.py <GMN traj_summary_*.txt> gmn_20261114 --gmn-id 20261114002748_QGcmG   # from a GMN row
python scripts/analyse.py my_fall_2025                         # fetches ERA5 and terrain, runs, writes the report
python scripts/screen_fireballs.py --month 2026-11 --cases      # new CNEOS fireballs that may have dropped meteorites
python scripts/track_video.py <video> --quiet 60                # find and track the fireball in a video (needs .[video])
```

[cases.md](docs/cases.md) lists every input and what it adds; [wide_priors.md](docs/wide_priors.md) shows how far
a trajectory alone gets.

### From Python

```python
import meteorfall as mf

case = mf.load_case("hamburg_2018")
observation = case.observation
atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
winds = case.winds("era5")

runs = mf.run_monte_carlo(observation, case.meteoroid(), atmosphere, winds[0], n_runs=1000,
                          uncertainty=case.fall_uncertainty(winds), terrain=case.terrain)
print(mf.FindScore.from_comparisons(mf.compare_finds(runs, case.recoveries, mf.TrackFrame.from_observation(observation))))

orbit = mf.orbit_from_entry(observation, mf.EarthEphemeris.default())
print(orbit.as_degrees())
```

## Documentation

The [documentation index](docs/README.md) is grouped by what you want to do:

- **Use it:** [falls as data](docs/cases.md), [figures](docs/plotting.md), [fireball screen](docs/screening.md), [videos](docs/video.md)
- **Check it:** [status](docs/status.md), [Novo Mesto test](docs/novo_mesto.md), falls after the freeze ([Almahata Sitta](docs/almahata_sitta.md), [Motopi Pan](docs/motopi_pan.md), [Winchcombe](docs/winchcombe.md), [Murrili](docs/murrili.md)), [wide priors](docs/wide_priors.md), [reproduction](docs/reproduction.md), [review and fix log](docs/review.md)
- **How it works:** [model](docs/model.md), [wind](docs/wind.md), [terrain](docs/terrain.md), [materials](docs/materials.md), [origin](docs/origin.md), [source region](docs/source_region.md)
- **Data:** [sources](docs/sources.md), [the nine falls](data/README.md), [results](results/README.md), [other falls with public data](docs/validation_data.md)

The one-off studies behind these pages are in `scripts/studies/`. Planned work is in the
[issues](https://github.com/ocayon/MeteorFall/issues).

## Related Tools

The physics of meteoroid flight is well established; several groups have their own models. MeteorFall's aim is an
open package that runs the whole chain and is checked against finds, with every input traceable. No other open code
we know of links the fragmentation, the dark flight with winds and terrain, and the orbit.

- **[WMPL](https://github.com/wmpg/WesternMeteorPyLib)** (Vida et al. 2020; MIT): trajectory solving, orbits, the
  MetSim ablation and fragmentation model with light-curve fitting, and numerical orbits (REBOUND). It has no dark
  flight: the Western group's dark-flight code is separate and not public. MeteorFall reads WMPL reports, and is
  compared with MetSim and with the group's published dark-flight endpoints on Novo Mesto.
- **[DFN_darkflight](https://github.com/desertfireballnetwork)** (Towner et al. 2022; MIT): the dark flight of the
  Desert Fireball Network: drag by Mach and Reynolds number and shape, WRF winds, terrain. It starts at the end of
  the luminous flight: no fragmentation, no orbit.
- **Moscati et al. (2026)** (arXiv:2609.01722): the closest published analogue, from an orbit to a strewn field,
  validated on five events; its outputs are on Zenodo, its solver code is not released.

More tools and data: [validation_data.md](docs/validation_data.md#open-source-references).

## Data and Credits

| Source | Used for | Licence |
|---|---|---|
| Fall papers and data records (Brown et al. 2019; Borovička et al. 2013; Tóth et al. 2015; Spurný et al. 2020; Vida et al. 2026; Egal et al. 2025; Shaddad et al. 2010; Farnocchia et al. 2017; Jenniskens et al. 2021; McMullan et al. 2024; Devillepoix et al. 2022; Russell et al. 2024; Sansom et al. 2020; Towner et al. 2022) | Trajectories, fragmentation, finds, reference orbits | Numbers from the papers; data records CC BY 4.0 |
| ERA5 (ECMWF, Copernicus Climate Change Service) | Winds | CC BY 4.0 |
| AWS Terrain Tiles (SRTM, GMTED2010, 3DEP, EU-DEM and others) | Ground heights | [Attribution](docs/terrain.md#attribution) |
| NRLMSISE-00 (`pymsis`) | Air density | MIT |
| JPL DE440s | Earth and planets | Public |
| CNEOS, GOES GLM, NEXRAD (NASA, NOAA) | Fireball screen | Public |
| Global Meteor Network, UKMON | Camera trajectories | CC BY 4.0 |

Every database, paper and data record, with what is taken from each and how to credit it:
**[docs/sources.md](docs/sources.md)**. Each fall's `data/<fall>/README.md` gives the table or file behind every value.

## Background

MeteorFall began as the bachelor thesis *Numerical model of the trajectory of meteoroids* (O. Cayon, ESEIAAT,
Universitat Politècnica de Catalunya, 2020), a MATLAB model validated on the Hamburg fall. This repository ports it
to Python (tag `thesis-reproduction`), fixes what a review found, and extends it with ERA5 winds, terrain,
published fragmentation, an orbit Monte Carlo with the source region, four more falls, light-curve fitting and the
fireball screen; since the model freeze it is tested on four falls it was not built on. The development record is
in [status.md](docs/status.md#development-record).

When you use a result, cite this repository, the thesis, and the papers and data records of the falls you use
([how to credit](docs/sources.md#how-to-credit)).

## License

MIT, see [LICENSE](LICENSE). The data in `data/` keep the licences of their sources ([data/README.md](data/README.md)).
