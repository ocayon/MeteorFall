# Documentation Index

Grouped by what you want to do. New here: read the [README](../README.md), look at the
[results of the nine falls](../results/README.md), then [status.md](status.md).

## Use It

- **[cases.md](cases.md)**: falls as data, and the analysis of a fall
  - One folder per fall: `case.json`, finds, cached winds and terrain
  - The minimum input (the observed trajectory) and what each optional input adds
  - `scripts/analyse.py <fall>`: report, figures and results in `results/<fall>/`; adding a fall
  - A fireball of the Global Meteor Network from one row of its trajectory summaries; choosing an event
- **[plotting.md](plotting.md)**: figures and the approach animation
  - Strewn field on the terrain, atmospheric flight of a representative run
  - Heliocentric orbit, source-region diagrams, orbit uncertainty
  - Animation from the Solar System down to the strewn field
- **[screening.md](screening.md)**: screening the CNEOS fireballs for possible meteorite falls
  - The screen, the CNEOS mass against five falls, GLM light curves and NEXRAD scans as independent checks
  - Camera trajectories: GMN and UKMON searched for each candidate; where to ask the other networks
- **[video.md](video.md)**: fireball videos, finding and tracking the fireball
  - Background, two-scale detection, tracking along the line; raw light curves
  - Test on the open Ådalen videos: where it works (Larvik) and where a person is needed (Tampere)

## Check It: Validation

- **[status.md](status.md)**: what is validated on the nine falls, how well, and the known gaps, ranked
- **[novo_mesto.md](novo_mesto.md)**: Novo Mesto (2020), an independent test of the dark flight
  - MeteorFall against the published dark flight for the same release and wind (agreement within 250 m)
  - Release points matter more than shape or material; why drag does not explain Hamburg's offset
  - Light curve against the observed curve and MetSim; releases of mass fitted to the light curve
- **[saint_pierre_le_viger.md](saint_pierre_le_viger.md)**: Saint-Pierre-le-Viger (2023 CX1), releases fitted to its light curve and the stones flown from them
- Falls added after the model freeze, run without tuning (out of sample):
  - **[almahata_sitta.md](almahata_sitta.md)**: Almahata Sitta (2008 TC3), 567 finds; the field in the right place, the stones too heavy for where they land
  - **[motopi_pan.md](motopi_pan.md)**: Motopi Pan (2018 LA), one catastrophic flare with an assumed share of stones
  - **[winchcombe.md](winchcombe.md)**: Winchcombe (CM2), the published fragmentation; the main mass 1.4 km short
  - **[murrili.md](murrili.md)**: Murrili, a single body without fragmentation, against the DFN fall line
- **[wide_priors.md](wide_priors.md)**: how far a trajectory alone gets, with strewn fields from wide priors
  - Unknown mass and strength drawn over wide ranges, the observed end height as a filter, against the finds of three falls
- **[reproduction.md](reproduction.md)**: verification of the Python port against the original MATLAB code
- **[review.md](review.md)**: review of the thesis model and code, the fix log, and where the strewn field stands
  - Findings R1-R17 and their effect on the results
  - Calibrated fragmentation, the comparison at the finds, the Monte Carlo with sampled inputs

## How It Works: the Model

- **[model.md](model.md)**: condensed model description, based on the 2020 thesis
  - Reference frames, equations of motion, atmosphere and wind
  - Fragmentation model of the thesis, orbit determination
  - Hamburg (2018) inputs, results and sensitivity study
- **[wind.md](wind.md)**: wind from ERA5
  - Why ERA5 over GFS; access without an account (ARCO-ERA5) or through the CDS API
  - The wind near the ground from the surface fields; Hamburg: ERA5 against GFS
- **[terrain.md](terrain.md)**: terrain under the strewn field
  - AWS Terrain Tiles, geoid heights, stones landing on the real ground
- **[materials.md](materials.md)**: material properties by meteorite class
  - Bulk density, the two fragmentation strengths, ablation coefficients, fragment shape and drag, with sources
  - Defaults used when `case.json` gives only the class
- **[origin.md](origin.md)**: how the origin of a meteoroid is estimated, and for which meteoroids it works
  - Fireball, geocentric radiant, heliocentric orbit, orbit clones, NEO group, Tisserand parameter, resonances
  - Limits: slow, low-inclination, near-parabolic and unobserved falls; size and composition
- **[source_region.md](source_region.md)**: pre-encounter orbit and source region, reference values and models
  - Analytic (Ceplecha 1987) against numerical (REBOUND/ASSIST) orbit determination
  - Escape-route probability models (Granvik, NEOMOD, Deam et al.) and their size ranges

## Data and Sources

- **[sources.md](sources.md)**: every database, data record and paper MeteorFall uses, with licences and how to credit them
- **[../data/README.md](../data/README.md)**: the nine falls as a dataset (inputs and finds, each value with its source)
- **[../results/README.md](../results/README.md)**: the results of the nine falls, with their figures and reports
- **[validation_data.md](validation_data.md)**: public data of other meteorite falls; open-source tools; recommended next falls
