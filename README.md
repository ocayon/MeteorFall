# MeteorFall

A numerical model of a meteoroid's flight through the atmosphere. It predicts the strewn field of meteorite fragments on the ground and reconstructs the heliocentric orbit of the meteoroid before it met the Earth. The model integrates the single-body drag and ablation equations in the Earth-fixed frame, with NRLMSISE-00 density, GFS winds and a hybrid discrete fragmentation model. It converts the observed entry state into Keplerian elements.

This repository ports and extends the MATLAB model from the bachelor thesis *Numerical model of the trajectory of meteoroids* (O. Cayon, ESEIAAT-UPC, 2020). The thesis validated the model on the Hamburg (Michigan) meteorite fall of 17 January 2018.

## Status

- [x] Model summary and code review ([docs](docs/README.md))
- [x] Python port reproducing the thesis results, verified against the original MATLAB code (tag `thesis-reproduction`, [details](docs/reproduction.md))
- [x] Bug fixes from the review, one commit each, with their effect on the results ([fix log](docs/review.md#fix-log)). The orbit now agrees with Brown et al. (2019) within 1σ in all five elements
- [ ] Orbit determination by backward N-body integration with uncertainties
- [x] Orbit Monte Carlo with NEO group, Tisserand parameter, belt zone and resonances ([results](docs/source_region.md#orbit-monte-carlo-analytic-method))
- [ ] Escape-route probabilities from a NEO population model

## Documentation

**Model**
- [Model Summary](docs/model.md)
- [Orbit and Source Region](docs/source_region.md)
- [Where a Meteoroid Came From](docs/origin.md)
- [Wind from ERA5](docs/wind.md)
- [Validation Data of Other Falls](docs/validation_data.md)
- [Novo Mesto: Test of the Dark Flight](docs/novo_mesto.md)

**Review**
- [Review of the Thesis Model and MATLAB Code](docs/review.md)
- [Reproduction of the Thesis Results](docs/reproduction.md)

**Figures**
- [Figures and Animation](docs/plotting.md)

## Installation

```bash
python -m venv venv
venv/Scripts/activate        # Windows; source venv/bin/activate elsewhere
pip install -e ".[dev]"
pytest -m "not slow"
```

The orbit uses a JPL ephemeris: set `METEORFALL_SPK` to a DE4xx `.bsp` file, or DE440s is downloaded on first use.

## Usage

```python
import meteorfall as mf

observation = mf.hamburg_2018()
properties = mf.hamburg_2018_thesis_baseline()
atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
gfs = mf.GfsWindSubset.load(mf.hamburg_2018_data_dir() / "gfs_wind_subset_20180117.npz")
wind = mf.profile_from_gfs(gfs, observation.end_lat_deg, observation.end_lon_deg)

result = mf.simulate_fall(observation, properties, atmosphere, wind, mf.NumpyRandomSource(seed=1))
print(result.n_breakups, result.impact_points[:3], result.impact_masses[:3])

orbit = mf.orbit_from_entry(observation, mf.EarthEphemeris.default())
print(orbit.as_degrees())
```

### Analysing a fall

Each fall is a folder `data/<fall>/` with a `case.json` (trajectory, uncertainties, meteoroid and fragmentation events, wind times, finds; every value with its source), cached ERA5 winds and terrain. `mf.load_case("hamburg_2018")` reads it; adding a fall means adding a folder ([docs/cases.md](docs/cases.md)). For any fall:

```bash
python scripts/analyse.py hamburg_2018      # everything: downloads missing winds and terrain, runs, writes results/hamburg_2018/
python scripts/analyse.py novo_mesto_2020
```

`results/<fall>/` then holds `report.md` (strewn field, orbit, origin, material, finds; from the template `src/meteorfall/templates/report.md`), `figures/`, `results.npz` (every stone of every run, the inputs drawn, the orbit clones) and `summary.json`. The minimum input is the observed trajectory; [docs/cases.md](docs/cases.md) lists what each optional input adds.

Study scripts: `scripts/hamburg_summary.py` (Hamburg against the thesis and Brown et al., the record of each fix) and `scripts/novo_mesto_dark_flight.py` (the dark-flight test, [docs/novo_mesto.md](docs/novo_mesto.md)).

## License

MIT, see [LICENSE](LICENSE).
