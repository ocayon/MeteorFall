# How Far a Trajectory Alone Gets: Strewn Fields from Wide Priors

## Question

A fireball seen by a camera network comes with its trajectory, the errors of its radiant and speed, the end
height of the luminous flight, and at best a rough photometric mass. It comes without fragmentation events or a
strength. Can a Monte Carlo over wide ranges of these unknowns still give a strewn field that contains the
meteorites, and does the end height, which every trajectory solution gives, narrow it?

`scripts/wide_priors.py` answers this on the three falls with a published fragmentation model and finds. It keeps
what a network would give and throws away the fragmentation knowledge.

## Set-up

| Model | Meteoroid | Drawn in each run |
|---|---|---|
| **published** | The case's own model (`scripts/analyse.py`): fitted drag, published fragmentation events | Trajectory errors, wind scenario, event heights or pressures, fragment shapes (the case's `monte_carlo`) |
| **wide** | Generic stony defaults (3400 kg/m³, ablation 4 × 10⁻⁹ s²/m², sphere drag), the thesis cascade instead of the events, the published entry mass | As above without the events, plus the entry mass (log-uniform, 0.1–10 × the published mass) and the strength (log-uniform, 0.1–10 MPa) |
| **wide + end height** | The runs of *wide* whose model stops glowing within 3 km of the observed end height | – |

The model's luminous end is the lowest height at which a fragment of 5 g or more that reaches the ground still
moves faster than the luminous speed (`meteorfall.diagnostics.luminous_end`). The entry mass and the strength are
the new `monte_carlo` ranges `mass_factor` and `strength_factor` of a `case.json` ([cases.md](cases.md)).

All runs: 1000 falls per model, ERA5 winds, terrain, seed 2020. Finds count as covered when a model stone of any
mass lands within 250 m in some run; "runs at a find" is the mean over finds of the fraction of runs that do so. The
along-track medians compare the model stones in the mass range of the finds with the finds.

## Results

| Fall (finds, observed end) | Model | Runs | Finds covered | Runs at a find | Along track, model median (10–90 %) | Finds, median |
|---|---|---|---|---|---|---|
| Hamburg 2018 (26, 19.7 km) | published | 1000 | 86 % | 21.4 % | −3.91 (−6.6 to −2.1) km | −0.53 km |
| | wide | 1000 | 91 % | 26.9 % | −3.68 (−7.1 to −1.5) km | |
| | wide + end height | 412 | 86 % | 43.0 % | −2.64 (−5.8 to −0.8) km | |
| Košice 2010 (78, 17.4 km) | published | 1000 | 97 % | 39.2 % | +6.08 (+5.2 to +7.3) km | +6.23 km |
| | wide | 1000 | 100 % | 28.9 % | +4.63 (+4.1 to +5.4) km | |
| | wide + end height | 353 | 100 % | 38.5 % | +5.00 (+4.5 to +5.7) km | |
| Žďár nad Sázavou 2014 (3, 24.8 km) | published | 1000 | 100 % | 50.3 % | −9.89 (−14.1 to −3.6) km | +1.39 km |
| | wide | 1000 | 100 % | 35.7 % | −3.94 (−11.5 to +2.2) km | |
| | wide + end height | 393 | 100 % | 60.4 % | −1.62 (−9.4 to +3.6) km | |

What the end height keeps of the drawn ranges:

| Fall | Runs kept | Mass factor kept (10–90 %), drawn 0.1–10 | Strength kept (10–90 %), drawn 0.1–10 MPa |
|---|---|---|---|
| Hamburg | 41 % | 0.17–6 | 0.3–2.2 MPa |
| Košice | 35 % | 0.14–6.1 | 0.25–1.5 MPa |
| Žďár nad Sázavou | 39 % | 0.15–6.2 | 0.21–1.5 MPa |

## What It Means

- **The trajectory alone covers the finds.** With wide priors the Monte Carlo puts stones at as many finds as the
  published fragmentation models, or more, in all three falls. The field is wider, which is the honest answer to
  not knowing the fragmentation.
- **The end height is a useful first constraint.** Keeping the runs that end within 3 km of the observed end raises
  the fraction of runs at each find, to the published model's level or above, and narrows the strength to about
  0.2–2 MPa in all three falls.
- **It does not constrain the mass.** The kept runs still span 0.15–6 times the published mass. The mass needs
  another observable: the light curve or the deceleration.
- **Along the track the result depends on the fall.** With the end height, the field moves towards the finds at
  Hamburg (−2.6 against −3.9 km for the published model; finds −0.5 km) and Žďár (−1.6 against −9.9 km; finds
  +1.4 km, but only three finds). At Košice it stays 1.2 km short of the finds, where its eight published
  fragmentation events place the stones within 0.15 km. Where the stones leave the luminous flight remains the main
  lever ([novo_mesto.md](novo_mesto.md)); fitting the events to the light curve
  ([issue #1](https://github.com/ocayon/MeteorFall/issues/1)) is the step that would narrow it.

So a fresh fireball can be given a strewn field from its trajectory, with an uncertainty that follows from what is
unknown, and each further observation (end height, then light curve, then release points) can be added as a
narrower range or a filter on the runs.

## Limits of This Test

- The mass range is centred on the published mass. A photometric mass can be off by more than the luminous
  efficiency alone ([cases.md](cases.md#a-fireball-from-the-global-meteor-network)); the factor 10 either way is
  meant to cover that, but was not tested off-centre.
- The 3 km tolerance on the end height was chosen, not tuned; one seed; three falls, one with three finds.
- The luminous end re-flies every surviving fragment of 5 g or more, which makes this test slow (25 min for Košice
  on all cores). Recording it during the main integration would make the filter almost free.

```bash
python scripts/wide_priors.py                 # the three falls, 1000 runs each (about 45 min)
python scripts/wide_priors.py --falls zdar_nad_sazavou_2014 --runs 100 --tolerance 2
```
