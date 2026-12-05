# Motopi Pan (2018 LA): an Out-of-Sample Fall

Motopi Pan is the second fall added after the model freeze (tag `freeze-2026-12`). Nothing in `src/` was
changed. No input was chosen by looking at where the meteorites lie or at their masses; the finds were compared
only at the end. Case: [`data/motopi_pan_2018/`](../data/motopi_pan_2018/README.md); full results:
[`results/motopi_pan_2018/report.md`](../results/motopi_pan_2018/report.md).

## Inputs

| Input | Value | Source |
|---|---|---|
| Trajectory | Drag-free path of the asteroid (JPL solution 8): 100 km at 21.378885° S, 24.772478° E, 16:44:01.59 UTC; 16.999 km/s; radiant azimuth 95.19°, elevation 25.14° | Jenniskens et al. (2021), Tables 4 and 6 |
| Trajectory errors | 0.01° in azimuth and elevation, 1 m/s | Table 6 |
| Meteoroid | 5,700 kg (0.6–2.5 × drawn), howardite class density (2870 kg/m³) and ablation, a sphere's K | Jenniskens et al. (2021), Discussion; `data/materials.json` |
| Fragmentation | One terminal event at the video flare, 27.8 km (drawn ± 0.9 km, the paper's 2σ) | Jenniskens et al. (2021), video triangulation |
| Stones | 0.1–10 % of the mass at the flare (dust fraction 0.90–0.999), 40 stones on the default power law (s = 1) | Assumption (below) |
| Wind | ERA5 at the flare time, with the default wind error | |
| Finds | All 23 of Table 7; the 20 of 1 g or more are compared | Jenniskens et al. (2021) |
| Reference orbit | JPL Horizons elements at 2018-05-03 TDB, a month before impact | JPL#8 |

**What was approximated or assumed.**

- **No camera trajectory is published.** Distant security videos located only the flare (27.8 ± 0.9 km). The
  trajectory is the asteroid's path without the atmosphere, which JPL fitted to the telescopic astrometry with
  the video flare and the satellite time as constraints. As for Almahata Sitta, the end point is computed: the
  point at 27.8 km on the straight line from the published 100 km point along the published radiant. In calm air
  the integrated flight then passes within 10 m of the published path at 60–20 km. On that path the flare lies
  1.1 km down-range and 0.65 km north of the video triangulation, within its errors.
- **The position along the track is uncertain by about 2 km** (1σ footprint 2.14 × 0.34 km at the flare). The
  model does not draw it, because it does not vary the end point (#5).
- **Entry mass.** 5,700 kg is the paper's adopted value. It combines the telescopic brightness, the impact energy
  and the cosmogenic nuclides measured in the meteorites; it is not a total of the found masses. The drawn range
  runs from 3.5 t (the paper's 133 cm diameter for a V-type albedo) to 14.5 t (the upper infrasound estimate).
- **The share of the mass that became stones is not published.** It is drawn wide, 0.1–10 %, around the
  catastrophic disruptions of other falls (Saint-Pierre-le-Viger lost about 98 % in one disruption). The number
  of stones (40) and their mass distribution are assumptions as well. All three were set before the finds were
  compared. This is the weakest input of the case.
- **An alternative without assumed fractions** was also run: the model's default cascade of binary breakups,
  starting at the dynamic pressure at the flare (6.34 MPa). It is reported below for comparison and was chosen
  as the alternative, not the headline, before the finds were compared.

## Strewn Field

![Strewn field: model stones of 1000 runs against the finds](../results/motopi_pan_2018/figures/strewn_field.png)

| 1000 runs | Model | Finds |
|---|---|---|
| Share of runs with a stone within 250 m of a find (mean over the 20 finds) | 0.3 % | |
| Finds with a model stone within 250 m in some run | 80 % (16 of 20) | |
| Median along track, stones of 1–110 g | +3.29 km | −2.44 km |
| Median along track, stones of 1–20 g | −0.88 km | −2.44 km |
| Mean across track, stones of 1–110 g | −0.35 km | −0.78 km |
| Median across track, stones of 1–20 g | −0.81 km | −0.82 km (all finds) |
| Along-track shift per decade of mass | 6.8 km | 3.3 km |
| Model mass at the finds (median) | 2.5 × found | |
| Stones of the found masses, model minus finds | −0.84 km along, −0.40 km across | |
| Stones of 1–110 g per run | 2.4 | 20 of 1 g or more found |
| Mass on the ground per run | 182 kg (mean; 30–377 kg, 10–90 %) | 0.122 kg found |
| Largest stone | 38 kg (median over runs) | 17.9 g |

Along-track positions are measured from below the computed end point, positive in the direction of flight (west);
across-track positive to the left (south).

- **The model rarely puts a stone where a find is.** On average a find has a model stone within 250 m in 0.3 % of
  the runs, against 21–50 % at Hamburg, Košice and Žďár ([wide_priors.md](wide_priors.md)). Four finds in five have one in at least one run.
- **The reason is the mass distribution, not the place.** Each run puts 40 stones on the ground, mostly of
  kilograms: the median stone weighs 1.4 kg, and only 2.4 stones per run weigh 1–110 g (0.26 weigh 1–20 g).
  The finds are 0.5–18 g. Where the model does drop stones of a few grams, it drops them close to the finds:
  its 1–20 g stones land 1.6 km down-range of the finds' median and at the same distance across the track. At
  the place of a find the model's stones are 2.5 times its mass (median). The model puts stones of each found mass
  0.84 km up-track and 0.40 km to the right of where they were found.
- **The model's field is long and heavy.** It runs from 8 km before to 45 km past the end point, with kilogram
  stones from about 5 km on. No stone heavier than 18 g was found; the paper does not say how far down-range the
  search went. Mass on the ground per run (182 kg) is 1500 times the found mass. Both follow from the assumed
  0.1–10 % that survives the flare, not from the finds.
- **Mass sorting is twice as steep in the model.** Its stones move 6.8 km along the track per decade of mass,
  the finds 3.3 km (only 20 finds, over a factor of 18 in mass).
- **Across the track the model roughly agrees.** The finds lie 0.8 km right (north) of the track. The model's
  stones of 1–20 g have the same median (−0.81 km); matched mass by mass, they lie 0.4 km further right.
- **What moves the field.** The wind speed factor (correlation −0.26 with the median along-track position) and
  the height of the flare (−0.20); the entry mass hardly does.
- **Luminous end.** The model's fragments glow to 17.2 km. The end of the luminous flight is not published (the
  report's "observed" 27.80 km is the computed end point at the flare height, not an observation).

![Atmospheric flight of the representative run](../results/motopi_pan_2018/figures/atmospheric_trajectory.png)

**The default cascade does not reproduce this fall.** Starting at 6.34 MPa, the binary breakups of the cascade
leave 7.5 pieces and 2.0 t on the ground per run (largest 650 kg). Almost no stone weighs less than 110 g (0.01
per run). No find has a model stone within 250 m in any run. The cascade releases little dust per breakup, so it
cannot make the single bright disruption the paper describes. A catastrophic flare at a known height needs a
published (or fitted) dust fraction.

## Orbit

| | Model (Ceplecha 1987) | JPL#8 at 2018-05-03 | Model − JPL |
|---|---|---|---|
| a [AU] | 1.37351 | 1.37372 | −0.00021 |
| e | 0.43026 | 0.43030 | −0.00004 |
| i [°] | 4.2791 | 4.2836 | −0.0046 |
| Ω [°] | 71.8813 | 71.8782 | +0.0031 |
| ω [°] | 256.0381 | 256.0427 | −0.0046 |
| q [AU] | 0.78254 | 0.78260 | −0.00006 |
| T_J | 4.7131 | 4.7123 | +0.0007 |
| Geocentric radiant | 244.1837°, −10.3250° | 244.1862°, −10.3206° (Table 6) | −0.0025°, −0.0044° |
| v_g [km/s] | 12.351 | 12.375 ± 0.002 (Table 6) | −0.024 |

- The orbit matches the telescopic orbit to 0.0002 AU in a and 0.005° in i and ω. These offsets are within the
  spread of the model's own clones (a ± 0.00035 AU, i ± 0.004°, ω ± 0.023°).
- The node is 0.003° off, the smallest offset of the analytic reduction among the falls so far (0.004–0.10°).
- The geocentric speed is 0.024 km/s below Table 6. That is small, but it is 15 times the published error.
- The formal sigmas of the telescopic orbit (Ω ± 0.000012°) are far below the model's clone spread, so offsets
  in sigmas mean little here. Between 2018-04-03 and 2018-05-03 the JPL elements drift by 0.001° in Ω and ω.

## Comparison with Moscati et al. (2026)

Moscati et al. (arXiv:2609.01722) predicted the strewn field before impact. They started from an orbit refit
with SkyMapper astrometry, with a 1σ impact uncertainty of 7.09 km, and used 33 finds (this case: the 23 of
Table 7). They report that all finds but one fall inside their 80 % probability area, and that the finds lie 1.67 km from
the centre of the predicted mass distribution.

- The two are not the same test. Their trajectory carried a 7 km uncertainty. This case uses the published path,
  constrained by the video flare, and does not vary its along-track position.
- The measures differ too. MeteorFall gives the share of runs with a stone within 250 m of each find (0.3 %),
  the finds covered in some run (80 %), and medians along the track for the same masses. It draws no
  probability areas. The centre of the model's mass on the ground lies 24 km down-range of the end point, far from
  the finds, because its stones are heavy. Its stones of 1–20 g land 1.6 km from the finds' median, a number
  close to Moscati et al.'s 1.67 km but not the same measure.
- Neither paper reports how well the masses are sorted along the track.

## References

- Egal, A., et al. (2025). Catastrophic disruption of asteroid 2023 CX1 and implications for planetary defence.
  *Nature Astronomy* 9, 1624.
- Jenniskens, P., et al. (2021). The impact and recovery of asteroid 2018 LA. *MAPS* 56,
  844–893. doi:10.1111/maps.13653 (arXiv:2105.05997).
- JPL Horizons and SBDB, 2018 LA, solution JPL#8 (read 2026-12-05).
- Moscati, A., et al. (2026). From orbit to ground: pre-impact meteorite strewn field predictions for imminent
  impactors and meteorite recovery. arXiv:2609.01722.
