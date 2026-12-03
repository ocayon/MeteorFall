# Documentation Index

## Model

1. **[model.md](model.md)** - Condensed model description, based on the 2020 thesis
   - Reference frames and transformations
   - Equations of motion (drag, ablation, gravity, fictitious forces)
   - Atmosphere (NRLMSISE-00) and wind (GFS) models
   - Hybrid fragmentation model (strength scaling, mass split, separation velocity)
   - Orbit determination (geocentric correction, heliocentric Keplerian elements)
   - Hamburg (2018) inputs, results and sensitivity study

2. **[source_region.md](source_region.md)** - Pre-encounter orbit and asteroid-belt source region
   - Hamburg reference orbit (Brown et al. 2019)
   - Analytic (Ceplecha 1987) vs numerical (REBOUND/ASSIST) orbit determination
   - NEO groups, Tisserand parameter, Jupiter resonances
   - Escape-route probability models (Granvik, NEOMOD, Deam et al.) and their size ranges

3. **[origin.md](origin.md)** - How the origin of a meteoroid is estimated, and for which meteoroids it works
   - Fireball → geocentric radiant → heliocentric orbit → orbit cloud → NEO group, Tisserand parameter, resonances
   - Escape-route probabilities and parent bodies (planned / outside the model)
   - Limits: slow, low-inclination, near-parabolic and unobserved falls; size and composition

5. **[validation_data.md](validation_data.md)** - Public data of other meteorite falls for cross-checking
   - Ranked falls with trajectories, finds, winds and open data packages
   - Asteroids observed before impact (orbits independent of the fireball)
   - Databases and APIs (meteorite orbits, Meteoritical Bulletin, CNEOS, JPL), conventions, recommended next falls

4. **[wind.md](wind.md)** - Wind from ERA5
   - Why ERA5 over GFS (hourly, 0.25°, geopotential heights, ensemble)
   - Access without an account (ARCO-ERA5) or through the CDS API, setup, licence
   - Hamburg: ERA5 against GFS

6. **[novo_mesto.md](novo_mesto.md)** - Novo Mesto (2020): an independent test of the dark flight
   - MeteorFall against WMPL for the same release and wind (agreement within 300 m)
   - Drag each found stone needs: 0.9-2.9 times a sphere
   - Why the drag of the fragments does not explain Hamburg's offset

4b. **[terrain.md](terrain.md)** - Terrain under the strewn field
   - AWS Terrain Tiles, geoid heights, stones landing on the real ground

4c. **[cases.md](cases.md)** - Falls as data: one folder per fall, `case.json`, adding a fall

## Review

7. **[review.md](review.md)** - Critical review of the thesis model and MATLAB code
   - Ranked findings for the trajectory model (wind coupling, fragmentation cascade, separation law)
   - Ranked findings for the orbit model (radiant corrections, barycentre, backward integration)
   - Thesis errata
   - Python port plan

8. **[reproduction.md](reproduction.md)** - Verification of the Python port against the original MATLAB code
   - MATLAB reference harness and its overrides
   - Component and end-to-end comparisons (same random draws)
   - Run time, MATLAB vs Python

## Figures

9. **[plotting.md](plotting.md)** - Figures and the approach animation
   - Strewn field against the recovered meteorites, atmospheric flight of one fall
   - Heliocentric orbit among the planets, source-region (a, e) and (a, i) diagrams
   - Animation from the Solar System down to the strewn field, and how to regenerate it
