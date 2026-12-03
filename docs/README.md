# Documentation Index

## Using MeteorFall

1. **[cases.md](cases.md)** - Falls as data and the analysis of a fall
   - One folder per fall: `case.json`, finds, cached winds and terrain
   - The minimum input (the observed trajectory) and what each optional input adds
   - `scripts/analyse.py <fall>`: report, figures and results in `results/<fall>/`; adding a fall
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

## Orbit and Origin

6. **[origin.md](origin.md)** - How the origin of a meteoroid is estimated, and for which meteoroids it works
   - Fireball, geocentric radiant, heliocentric orbit, orbit clones, NEO group, Tisserand parameter, resonances
   - Escape-route probabilities and parent bodies (planned / outside the model)
   - Limits: slow, low-inclination, near-parabolic and unobserved falls; size and composition
7. **[source_region.md](source_region.md)** - Pre-encounter orbit and source region: reference values and models
   - Hamburg reference orbit (Brown et al. 2019) and the orbit Monte Carlo
   - Analytic (Ceplecha 1987) vs numerical (REBOUND/ASSIST) orbit determination
   - Escape-route probability models (Granvik, NEOMOD, Deam et al.) and their size ranges

## Review and Validation

8. **[review.md](review.md)** - Review of the thesis model and code, the fix log, and where the strewn field stands
   - Findings R1-R17 and their effect on the results
   - Calibrated fragmentation, the comparison at the finds, the Monte Carlo with sampled inputs
9. **[reproduction.md](reproduction.md)** - Verification of the Python port against the original MATLAB code
10. **[novo_mesto.md](novo_mesto.md)** - Novo Mesto (2020): an independent test of the dark flight
    - MeteorFall against WMPL for the same release and wind (agreement within 300 m)
    - The drag each found stone needs (0.9-2.9 times a sphere), and why it does not explain Hamburg's offset
11. **[validation_data.md](validation_data.md)** - Public data of other meteorite falls for cross-checking
    - Ranked falls, asteroids observed before impact, databases and APIs, recommended next falls
