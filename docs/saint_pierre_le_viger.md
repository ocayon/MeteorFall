# Saint-Pierre-le-Viger (2023 CX1): Releases from the Light Curve

Saint-Pierre-le-Viger is the second fall with both an open light curve and finds (Egal et al. 2025; data record
doi:10.5281/zenodo.15328378, CC BY 4.0). Its case has no fragmentation model: the strewn field starts from the two
release points of the published dark flights. This page fits where the meteoroid released its mass to the light
curve alone, as for Novo Mesto ([novo_mesto.md](novo_mesto.md#releases-fitted-to-the-light-curve)), and flies
stones from the fitted flight to the ground against the 100 finds ([#1](https://github.com/ocayon/MeteorFall/issues/1)).

## Light Curve

`data/saint_pierre_le_viger_2023/light_curve.csv` holds the absolute magnitudes of five video cameras and three
radiometers from 101.7 to 25.0 km (the record's `Fireball_Light_Curve.txt`, camera names left out).
`scripts/studies/saint_pierre_light_curve_fit.py` fits it with `meteorfall.lightcurve_fit`: dust released on a
1 km grid whose grains fly and slow down, then the heights of the noticeable releases. The meteoroid's other
properties are those of Egal et al. (Sect. 4.4): $\Gamma A$ = 0.7, density 3300 kg/m³, $\sigma$ = 0.003 s²/km².
Paris-Botzaris camera 20 saturates at about −12 mag below 38 km and is left out there.

![Saint-Pierre-le-Viger light curve fit](figures/saint_pierre_light_curve_fit.png)

**Above 60 km the light cannot be fitted.** The observed meteor brightens by 10.5 mag from 90 to 50 km; the air
density, which sets the light of a single body, rises by 6 mag over the same range. A body that makes the main
flare is therefore −4.6 mag at 90 km and −7.9 mag at 70 km, where the cameras saw about 0 and −3.5 mag. Releases of
mass can only add light, and fitting these points pulled the entry mass down to 200 kg and missed the flare (rms
1.9 mag). The meteoroid is probably still heating up high in the atmosphere, or its luminous efficiency is lower
in thin air; neither is in the model. Novo Mesto's curve starts at 70 km and did not show it. The fit uses the
702 points below 60 km.

| | Egal et al. (2025) | MeteorFall fit (below 60 km) |
|---|---|---|
| Entry mass | 650 ± 160 kg (Table 2) | 538 kg |
| Flares | 29.4 and 28.1 km (light-curve peaks); acoustic source 27.9 ± 1.0 km | 29.40 km (6 % of the main body), 28.85 km (10 %), 27.80 km (48 %), 27.01 km (60 %), 26.40 km (52 %) |
| Mass before the flare | 630 kg | 538 kg (nothing released above 29.4 km) |
| Left after the flare | 98 % lost in one disruption; 9 video fragments of 8.9 kg in all | 46 kg main body |
| rms | | 0.68 mag |

- **The entry mass agrees with the paper's** within its error, from the light curve alone.
- **The flare is placed where the paper puts it.** Most of the mass leaves between 29.4 and 26.4 km; the largest
  release, at 27.8 km, is 30 m from the main-flare release point of the published dark flights (27.77 km).
- **The rms is mostly the scatter between instruments**: Perros-Guirec reads about 1 mag brighter than the
  radiometers at 35–45 km. The model also shows a comb of peaks at the flare, where the observed curve is one smooth
  hump: the 1 km grid releases dust in steps.
- **What survives the flare is not constrained**, as at Novo Mesto: the fit releases only dust, so 46 kg go on as
  one body. The paper's photographed fragments add up to 8.9 kg.

## Stones from the Fitted Flight

`scripts/studies/saint_pierre_strewn_field.py` releases the case's two stone populations, with the same masses,
errors, ERA5 winds and seeds, once from the published release points and once from the fitted flight:

- **main flare** (1–500 g): the fitted main body at its largest release;
- **end of the luminous flight** (10 g–10 kg): the fitted main body where it slows to 3.5 km/s, the published
  speed there.

| Release | Published | Fitted flight |
|---|---|---|
| Main flare | 27.77 km, 49.80425° N 0.70040° E, 12.50 km/s | 27.80 km, 49.80520° N 0.70031° E, 13.02 km/s |
| End of the luminous flight | 19.47 km, 49.78988° N 0.79771° E, 3.50 km/s | 14.78 km, 49.78347° N 0.85557° E, 3.50 km/s |

![Saint-Pierre-le-Viger strewn field from the fitted flight](figures/saint_pierre_strewn_field_fit.png)

| 300 runs each | Published release points | Fitted flight |
|---|---|---|
| Finds with a model stone within 250 m | 100 % | 100 % |
| Mean fraction of runs with a stone within 250 m of a find | 0.15 | 0.16 |
| Model mass at the finds (median, found / model) | 0.7 | 0.6 |
| Stones of the found masses, along / across the track from the finds | −0.77 / −0.31 km | −0.69 / −0.18 km |

- **The light curve confirms the published main-flare release** to 100 m in position and 30 m in height, and the
  stones from it fall where the published ones do. Most finds (94 %, 5–8.5 km along the track) come from there.
- **The fitted end release is 4.7 km too low.** The 46 kg body left by the dust-only fit slows to 3.5 km/s at
  14.8 km, while the cameras lost the fireball at 18.9 km. Its stones land 4 km further down-track, past the
  four heaviest finds (93–490 g, 9.8–12.7 km along the track).
- **So the strewn field is about the same, not better.** The fitted flight confirms the flare; it cannot place
  the end of the flight, because the light curve does not say what survives the flare. Fragments that keep
  glowing after the flare (the paper's nine video fragments) would carry that, and the observed end of the light
  (18.9 km) and the deceleration could then constrain them. Both are open in
  [#1](https://github.com/ocayon/MeteorFall/issues/1).

The case itself is unchanged: its strewn field still starts from the published release points.

## Reference

Egal, A., Vida, D., Colas, F., et al. (2025). Catastrophic disruption of asteroid 2023 CX1 and implications for
planetary defence. *Nature Astronomy* 9, 1624. Data: Egal, A. (2025), doi:10.5281/zenodo.15328378 (CC BY 4.0).
