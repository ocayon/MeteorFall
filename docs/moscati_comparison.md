# The Four Shared Falls on the Metric of Moscati et al. (2026)

Moscati et al. (2026, Icarus, arXiv:2609.01722) predict strewn fields from the orbit of an asteroid seen before
impact, and check them on four falls that MeteorFall also has. Their numbers and ours could not be set side by
side: they count finds inside probability contours, we count runs with a stone near a find. This page scores the
frozen model's results (nothing re-run) on their metric. Study: `scripts/studies/moscati_metric.py` (issue #66).

**In short.** On Saint-Pierre-le-Viger and Almahata Sitta, MeteorFall holds about as many finds in its 95 %
region as Moscati et al. do, but over a wider area. Where their map can be measured (2023 CX1), their region is 30 %
smaller and centred on the finds; ours is denser 3.6 km down-track. Motopi Pan fails (0 of 23 finds inside 95 %,
against all but one inside their 80 %). Winchcombe holds all ten finds, but only with a wide kernel. The best-run
median distance does not measure prediction: chosen with the finds, the best of 1000 runs is 218–276 m from them
on every fall, Motopi Pan included.

![The four falls: MeteorFall's 50/80/95/99 % regions, the finds, and Moscati et al.'s contours for 2023 CX1](figures/moscati_metric.png)

## What They Measure

As far as the paper defines it (Sects. 3 and 5):

- **Contours.** A kernel density estimate of all impact points of all runs, "treating all fragments equally
  regardless of mass", with highest-density contours at 80, 95, 99 and 99.9 %. The kernel, the bandwidth and the
  grid are not given, nor are the areas. Their interactive map of 2023 CX1 says "100 m resolution" and starts its
  mass bins at 1 g.
- **Median offset.** The median distance between the finds and the impact points of one run, the run that
  "provides an especially close match to the recovered meteorites" (2023 CX1: 151 m; 2008 TC3: 138 m). For 2018 LA
  they give the distance of the finds from the centre of the distribution (1.67 km); for Winchcombe none.

## How It Is Computed Here

- All model stones of 1 g or more of the 1000 runs, in the track frame of each fall, counted equally.
- A Gaussian kernel with Scott's bandwidth per track axis, and with a fixed 100, 250 and 500 m, since the paper
  does not give one; on a 20 m grid. A highest-density region at level p is the set of cells of highest density
  that holds p of the probability. A find is inside if the density at its position is above that threshold.
- All finds of the case, of any mass (as Moscati et al. do). The lists differ slightly: 94 against their 93 for
  2023 CX1, 23 against their 33 for 2018 LA (only 23 positions are published, see `data/motopi_pan_2018/`).
- Offset of a run: for each find, the distance to the nearest model stone of that run; the median over the finds.
- For 2023 CX1, their 50, 80 and 95 % impact contours are read from their map (polylines in
  `strewn_field_interactive_2023CX1.html`, github.com/anna-moscati/strewn-fields-html, CC BY 4.0) and measured the
  same way. Their maps of the other three falls are not published.

## Finds Inside the Regions

Scott's bandwidth; finds inside / area of the region in km².

| Fall | Finds | 50 % | 80 % | 95 % | 99 % | 99.9 % | Moscati et al. report |
|---|---|---|---|---|---|---|---|
| Saint-Pierre-le-Viger (2023 CX1) | 94 | 20 % / 12.0 | 69 % / 25.7 | 99 % / 43.8 | 100 % / 61.7 | 100 % / 82.6 | 92 of 93 within 95 %, all within 99 % |
| Almahata Sitta (2008 TC3) | 623 | 72 % / 16.1 | 83 % / 34.1 | 91 % / 58.9 | 92 % / 87.3 | 93 % / 120.2 | 94.7 % within 95 %, all within 99 % |
| Motopi Pan (2018 LA) | 23 | 0 % / 6.8 | 0 % / 14.6 | 0 % / 26.1 | 13 % / 37.7 | 91 % / 51.9 | all but one of 33 within 80 % |
| Winchcombe (2021) | 10 | 60 % / 7.4 | 100 % / 17.6 | 100 % / 35.2 | 100 % / 47.2 | 100 % / 59.0 | 78 % (all but two) within 99.9 % |

**2023 CX1 against their map** (finds inside / area in km²):

| Region | Moscati et al. | MeteorFall |
|---|---|---|
| 50 % | 89 % / 7.5 | 20 % / 12.0 |
| 80 % | 94 % / 17.1 | 69 % / 25.7 |
| 95 % | 96 % / 30.7 | 99 % / 43.8 |

<details><summary>All bandwidths</summary>

| Fall | Bandwidth | 50 % | 80 % | 95 % | 99 % | 99.9 % |
|---|---|---|---|---|---|---|
| Saint-Pierre-le-Viger | 100 m | 22 % / 11.3 | 69 % / 24.0 | 96 % / 40.4 | 100 % / 56.1 | 100 % / 71.0 |
| Saint-Pierre-le-Viger | 250 m | 26 % / 12.0 | 71 % / 25.4 | 98 % / 43.0 | 100 % / 60.2 | 100 % / 79.6 |
| Saint-Pierre-le-Viger | 500 m | 40 % / 14.0 | 78 % / 29.8 | 99 % / 50.6 | 100 % / 71.6 | 100 % / 97.3 |
| Almahata Sitta | 100 m | 70 % / 16.0 | 84 % / 34.1 | 91 % / 59.0 | 92 % / 86.8 | 93 % / 116.4 |
| Almahata Sitta | 250 m | 79 % / 17.9 | 84 % / 39.7 | 93 % / 71.7 | 94 % / 110.0 | 95 % / 158.2 |
| Almahata Sitta | 500 m | 82 % / 22.4 | 88 % / 52.3 | 94 % / 98.9 | 97 % / 155.4 | 99 % / 230.4 |
| Motopi Pan | 100 m | 0 % / 7.0 | 0 % / 15.7 | 0 % / 28.8 | 22 % / 42.5 | 61 % / 58.1 |
| Motopi Pan | 250 m | 0 % / 9.1 | 0 % / 21.8 | 0 % / 42.0 | 39 % / 65.1 | 96 % / 96.0 |
| Motopi Pan | 500 m | 0 % / 14.2 | 0 % / 34.6 | 4 % / 67.6 | 52 % / 106.4 | 100 % / 161.7 |
| Winchcombe | 100 m | 50 % / 5.1 | 70 % / 11.8 | 70 % / 25.6 | 70 % / 35.0 | 70 % / 41.7 |
| Winchcombe | 250 m | 60 % / 6.1 | 70 % / 15.4 | 70 % / 33.2 | 80 % / 45.7 | 80 % / 56.5 |
| Winchcombe | 500 m | 70 % / 8.4 | 80 % / 23.1 | 100 % / 45.5 | 100 % / 63.0 | 100 % / 81.9 |

</details>

## Median Distance of One Run

| Fall | Best run (chosen with the finds) | Representative run (chosen without) | All runs: median (5–95 %) | Median of the finds to median of the stones | Moscati et al. report |
|---|---|---|---|---|---|
| Saint-Pierre-le-Viger (2023 CX1) | 224 m | 397 m | 789 m (283–1831) | 3.62 km | best run 151 m |
| Almahata Sitta (2008 TC3) | 231 m | 1085 m | 534 m (288–1058) | 1.57 km | best run 138 m |
| Motopi Pan (2018 LA) | 218 m | 5240 m | 11 822 m (3784–17 131) | 17.39 km | 1.67 km from the centre |
| Winchcombe (2021) | 276 m | 624 m | 965 m (558–1472) | 1.15 km | none |

The representative run is the one the report draws: its median along-track position is the median over the runs.

## What It Shows

- **The 95 % share alone cannot rank two models.** A wider field holds more finds. On 2023 CX1 both models hold
  nearly all finds at 95 %, but Moscati et al. need 30.7 km² and MeteorFall 43.8 km². Their 50 % region holds 89 %
  of the finds; ours 20 %. Their field is tighter and centred on the finds; ours is densest 3.6 km down-track of
  them. This is despite MeteorFall's better inputs here: it releases the stones from the two published release
  points, while they start from the orbit.
- **Almahata Sitta:** 91 % inside 95 % (theirs 94.7 %). Almost all the misses lie 1–3.5 km to the side of the
  track, where the model's field is only about 2 km wide: no fragments are thrown sideways at the breakups (#3).
- **Motopi Pan fails.** The model's field runs 45 km down-range with kilogram stones (docs/motopi_pan.md), so
  counting stones equally puts its densest part 17 km from the finds. Their field holds all but one find at 80 %.
- **Winchcombe depends on the bandwidth.** The model leaves about 5 stones of 1 g or more per run. Scott's rule
  smooths them into a broad region that holds all ten finds; a 100 m kernel holds seven, about as many as their
  99.9 % region (78 %). Without their bandwidth the two numbers do not compare.
- **The best-run distance does not measure prediction.** Chosen with the finds, the best of 1000 runs lies
  218–276 m from them on all four falls, including Motopi Pan, whose field misses the finds by 17 km. The run drawn
  without the finds is 2–24 times farther, and the median over all runs 2–54 times. Their 138–151 m is the same
  kind of number.

## For a Paper

- Report each region with its area, at a stated bandwidth; compare at equal area as well as at equal level.
- Do not use the best-run distance; give the spread over the runs, or a run chosen without the finds.
- Ask Moscati et al. for the bandwidth and the impact points of the four falls; with them our metric (runs with a
  stone within 250 m of a find) can be computed on their fields too.

## Reproduce

```bash
curl -L -o cx1.html https://raw.githubusercontent.com/anna-moscati/strewn-fields-html/master/strewn_field_interactive_2023CX1.html
python scripts/studies/moscati_metric.py --moscati-html cx1.html
```

Without `--moscati-html` the study skips their 2023 CX1 contours. It reads `results/<fall>/results.npz` and
writes `docs/figures/moscati_metric.png` and the tables above (Markdown, to stdout).

## References

- Moscati, A., Fenucci, M., Faggioli, L., Micheli, M., Ocaña, F., Cano, J. L. (2026). From orbit to ground:
  pre-impact meteorite strewn field predictions for imminent impactors and meteorite recovery. Icarus,
  doi:10.1016/j.icarus.2026.117303; arXiv:2609.01722. Interactive output: doi:10.5281/zenodo.18803957.
