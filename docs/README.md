# Documentation Index

## Using MeteorFall

1. **[cases.md](cases.md)** - Falls as data and the analysis of a fall
   - One folder per fall: `case.json`, finds, cached winds and terrain
   - The minimum input (the observed trajectory) and what each optional input adds
   - `scripts/analyse.py <fall>`: report, figures and results in `results/<fall>/`; adding a fall
   - A fireball of the Global Meteor Network from one row of its trajectory summaries; choosing an event
2. **[plotting.md](plotting.md)** - Figures and the approach animation
   - Strewn field on the terrain, atmospheric flight of a representative run
   - Heliocentric orbit, source-region diagrams, orbit uncertainty
   - Animation from the Solar System down to the strewn field

## Model

3. **[model.md](model.md)** - Condensed model description, based on the 2020 thesis
   - Reference frames, equations of motion, atmosphere and wind
   - Fragmentation model of the thesis, orbit determination
   - Hamburg (2018) inputs, results and sensitivity study
4. **[wind.md](wind.md)** - Wind from ERA5
   - Why ERA5 over GFS; access without an account (ARCO-ERA5) or through the CDS API
   - The wind near the ground from the surface fields; Hamburg: ERA5 against GFS
5. **[terrain.md](terrain.md)** - Terrain under the strewn field
   - AWS Terrain Tiles, geoid heights, stones landing on the real ground
6. **[materials.md](materials.md)** - Material properties by meteorite class
   - Bulk density, the two fragmentation strengths, ablation coefficients, fragment shape and drag, with sources
   - Defaults used when `case.json` gives only the class; what this means for Hamburg's values

## Orbit and Origin

7. **[origin.md](origin.md)** - How the origin of a meteoroid is estimated, and for which meteoroids it works
   - Fireball, geocentric radiant, heliocentric orbit, orbit clones, NEO group, Tisserand parameter, resonances
   - Escape-route probabilities and parent bodies (planned / outside the model)
   - Limits: slow, low-inclination, near-parabolic and unobserved falls; size and composition
8. **[source_region.md](source_region.md)** - Pre-encounter orbit and source region: reference values and models
   - Hamburg reference orbit (Brown et al. 2019) and the orbit Monte Carlo
   - Analytic (Ceplecha 1987) vs numerical (REBOUND/ASSIST) orbit determination
   - Escape-route probability models (Granvik, NEOMOD, Deam et al.) and their size ranges

## Review and Validation

9. **[status.md](status.md)** - Where MeteorFall stands: accuracy on the five falls and the known gaps, ranked
10. **[review.md](review.md)** - Review of the thesis model and code, the fix log, and where the strewn field stands
   - Findings R1-R17 and their effect on the results
   - Calibrated fragmentation, the comparison at the finds, the Monte Carlo with sampled inputs
11. **[reproduction.md](reproduction.md)** - Verification of the Python port against the original MATLAB code
12. **[novo_mesto.md](novo_mesto.md)** - Novo Mesto (2020): an independent test of the dark flight
    - MeteorFall against WMPL for the same release and wind (agreement within 300 m)
    - Release points matter more than shape or material; why drag does not explain Hamburg's offset
    - Light curve: MeteorFall's brightness model against the observed curve and MetSim (0.5 mag)
13. **[validation_data.md](validation_data.md)** - Public data of other meteorite falls for cross-checking
    - Ranked falls, asteroids observed before impact, databases and APIs, recommended next falls
14. **[wide_priors.md](wide_priors.md)** - How far a trajectory alone gets: strewn fields from wide priors
    - Unknown mass and strength drawn over wide ranges, the observed end height as a filter, against the finds of three falls

## Finding Falls and Their Observations

15. **[screening.md](screening.md)** - Screening the CNEOS fireballs for possible meteorite falls
    - The screen, the CNEOS mass against five falls, GLM light curves and NEXRAD scans as independent checks
    - Camera trajectories: GMN and UKMON searched for each candidate, checked on five falls; where to ask the other networks
16. **[video.md](video.md)** - Fireball videos: finding and tracking the fireball
    - Background, two-scale detection, novelty, tracking along the line; raw light curves
    - Test on the open Ådalen videos: where it works (Larvik) and where a person is needed (Tampere)
