# MeteorFall

A numerical model of a meteoroid's flight through the atmosphere. It predicts the strewn field of meteorite fragments on the ground and reconstructs the heliocentric orbit of the meteoroid before it met the Earth, with its likely source region. The model integrates the single-body drag and ablation equations in the Earth-fixed frame, with NRLMSISE-00 density, ERA5 winds, the fragmentation events observed in the light curve, and the real terrain. A Monte Carlo samples the observational and model uncertainties, and each fall gets a report comparing the strewn field with the recovered meteorites.

This repository ports and extends the MATLAB model from the bachelor thesis *Numerical model of the trajectory of meteoroids* (O. Cayon, ESEIAAT-UPC, 2020). The thesis validated the model on the Hamburg (Michigan) meteorite fall of 17 January 2018.

## Status

- [x] Model summary and code review ([docs](docs/README.md))
- [x] Python port reproducing the thesis results, verified against the original MATLAB code (tag `thesis-reproduction`, [details](docs/reproduction.md))
- [x] Bug fixes from the review, one commit each, with their effect on the results ([fix log](docs/review.md#fix-log)). The orbit now agrees with Brown et al. (2019) within 1σ in all five elements
- [x] Compiled integrator (numba): a fall in 0.2 s, 1000-run Monte Carlo sets in under a minute
- [x] Fragmentation calibrated on the flares Brown et al. observed; comparison with each recovered meteorite ([review](docs/review.md))
- [x] ERA5 winds and terrain, fetched automatically ([wind](docs/wind.md), [terrain](docs/terrain.md))
- [x] Orbit Monte Carlo with NEO group, Tisserand parameter, belt zone and resonances ([origin](docs/origin.md))
- [x] Falls as data and one script per fall, with a report ([cases](docs/cases.md))
- [x] Five falls: Hamburg, Košice, Žďár nad Sázavou, Novo Mesto ([dark-flight test](docs/novo_mesto.md)), Saint-Pierre-le-Viger (2023 CX1); accuracy per fall in [status](docs/status.md)
- [x] Material defaults by meteorite class, with sources ([materials](docs/materials.md))
- [x] Import from a WMPL trajectory report (`scripts/import_wmpl.py`)
- [x] Light curve of a simulated fall, tested on Novo Mesto ([light curve](docs/novo_mesto.md#light-curve))
- [x] Entry mass and releases of mass fitted to an observed light curve ([fit](docs/novo_mesto.md#releases-fitted-to-the-light-curve))
- [x] Camera trajectories for screened fireballs: GMN and UKMON searched automatically, other networks listed with their access route ([screening](docs/screening.md#camera-trajectories-gmn-and-ukmon))
- [x] Fireball found and tracked in videos, tested on the open Ådalen videos ([video](docs/video.md)); calibration and triangulation are left to the networks and WMPL (#30)

Planned work is tracked in the [issues](https://github.com/ocayon/MeteorFall/issues); [status](docs/status.md) explains what each gap costs.

## Documentation

See the [documentation index](docs/README.md). The main pages:

- [Status](docs/status.md): what is validated on the five falls, how well, and the known gaps
- [Falls as Data and the Analysis of a Fall](docs/cases.md): inputs, `scripts/analyse.py`, the report
- [Where a Meteoroid Came From](docs/origin.md): how the origin is estimated and for which meteoroids it works
- [Review and Fix Log](docs/review.md): the thesis model, every fix and where the strewn field stands
- [Novo Mesto: Test of the Dark Flight](docs/novo_mesto.md) and [Validation Data of Other Falls](docs/validation_data.md)

## Installation

```bash
python -m venv venv
venv/Scripts/activate        # Windows; source venv/bin/activate elsewhere
pip install -e ".[dev,era5]"  # era5: ERA5 winds from ARCO-ERA5, downloaded by scripts/analyse.py
pytest -m "not slow"
```

The extra `cds` (`cdsapi`, `h5netcdf`) adds the Copernicus CDS API as a fallback for ERA5 ([docs/wind.md](docs/wind.md)). The orbit uses a JPL ephemeris: set `METEORFALL_SPK` to a DE4xx `.bsp` file, or DE440s is downloaded on first use.

## Usage

### Analysing a fall

Each fall is a folder `data/<fall>/` with a `case.json` (trajectory, uncertainties, meteoroid and fragmentation events, wind times, finds; every value with its source), cached ERA5 winds and terrain. Adding a fall means adding a folder ([docs/cases.md](docs/cases.md)); new candidates come from screening the CNEOS fireballs ([docs/screening.md](docs/screening.md)). The minimum input is the observed trajectory, which gives the orbit and the origin only; a strewn field needs a meteoroid model or a published release point. [docs/cases.md](docs/cases.md) lists what each optional input adds. For any fall, one command:

```bash
python scripts/analyse.py hamburg_2018      # downloads missing winds and terrain, runs, writes results/hamburg_2018/
python scripts/analyse.py novo_mesto_2020
python scripts/import_wmpl.py <WMPL report> my_fall_2025 --title "My fall (Country) 2025"   # start a new fall
python scripts/import_wmpl.py <GMN traj_summary_*.txt> gmn_20261114 --gmn-id 20261114002748_QGcmG   # a GMN fireball
python scripts/screen_fireballs.py --month 2026-11 --cases   # new CNEOS fireballs that may have dropped meteorites
python scripts/track_video.py <video> --quiet 60             # find and track the fireball in a video (needs .[video])
```

`results/<fall>/` then holds `report.md` (strewn field, orbit, origin, material, finds; from the template `src/meteorfall/templates/report.md`), `figures/` (strewn field on the terrain, atmospheric flight, orbit, source region, approach animation), `results.npz` (every stone of every run, the inputs drawn, the orbit clones) and `summary.json`.

### From Python

```python
import meteorfall as mf

case = mf.load_case("hamburg_2018")
observation = case.observation
atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
winds = case.winds("era5")

result = mf.simulate_fall(observation, case.meteoroid(), atmosphere, winds[0], mf.NumpyRandomSource(seed=1),
                          terrain=case.terrain)
print(result.n_breakups, result.impact_points[:3], result.impact_masses[:3])

runs = mf.run_monte_carlo(observation, case.meteoroid(), atmosphere, winds[0], n_runs=1000,
                          uncertainty=case.fall_uncertainty(winds), terrain=case.terrain)
print(mf.FindScore.from_comparisons(mf.compare_finds(runs, case.recoveries, mf.TrackFrame.from_observation(observation))))

orbit = mf.orbit_from_entry(observation, mf.EarthEphemeris.default())
print(orbit.as_degrees())
```

Study scripts: `scripts/hamburg_summary.py` (Hamburg against the thesis and Brown et al., the record of each fix), `scripts/novo_mesto_dark_flight.py` (the dark-flight test, [docs/novo_mesto.md](docs/novo_mesto.md)), `scripts/novo_mesto_light_curve.py` (the light-curve test), `scripts/novo_mesto_light_curve_fit.py` (releases fitted to the light curve) and `scripts/fetch_era5.py` (ERA5 for any time and place, compared with GFS).

## License

MIT, see [LICENSE](LICENSE).
