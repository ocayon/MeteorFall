# Meteoroid Material Properties by Class

## Overview

A fall's `case.json` gives the meteorite class (for Hamburg, "H4 ordinary chondrite"), but often not the physical parameters the model needs. [`data/materials.json`](../data/materials.json) holds default values for each class: bulk density, the two fragmentation strengths, the ablation coefficient, and shape and drag guidance for the fragments. Every number comes from a paper, preprint or thesis that was opened while compiling the file. Where no verified value exists, the field is `null`.

The values have very different standing:

| Parameter | How well it is known | Basis |
|---|---|---|
| Bulk density | Well, for all stony classes | Laboratory measurements of hundreds of meteorite falls with one method (Macke 2010) |
| Strength, ordinary chondrites | Fairly well, per family | Fragmentation models of 7 instrumentally observed falls (Borovička et al. 2020) |
| Strength, other classes | Poorly: one or two falls per class, many classes none | Individual fall papers |
| Intrinsic ablation coefficient | One canonical value for all stones | Fits of fragmentation models (Ceplecha & ReVelle 2005; Borovička et al. 2020) |
| Apparent ablation coefficient | Per fireball type, not per class | Single-body fits of network fireballs (Ceplecha et al. 1998) |
| Shape and drag of fragments | A plausible range, not a value | Dark-flight case studies (Towner et al. 2022; McMullan et al. 2024) |

## What Each Parameter Does in the Model

The equations are those of [model.md](model.md#equations-of-motion):

$$
\frac{d\mathbf{v}}{dt} = -K\rho_a m^{-1/3}|\mathbf{v}_r|\mathbf{v}_r + \dots,\qquad
\frac{dm}{dt} = -K\sigma\rho_a m^{2/3}|\mathbf{v}_r|^3,\qquad
K = \Gamma A\,\rho_m^{-2/3}
$$

- **Bulk density** $\rho_m$ enters only through $K$. A stone 10% denser has a $K$ 6% smaller, so it slows down a little later and travels a little further. In dark flight it shifts a stone along the fall line, as a slightly larger mass would. It also sets the size of a fragment of given mass, which matters for the separation speed ([model.md](model.md#fragmentation)).
- **Grain density and porosity** are not used by the model. They are listed because they show how much of a class's bulk density is pore space, and because weathering changes them: finds have lower grain density and porosity than falls.
- **Strength** $S$ is the dynamic pressure $\rho_a v^2$ at which a body breaks. Meteoroids break in two phases (below): a weak first phase high up and a main phase lower down. The first phase sets where the body first loses mass; the main phase sets where the fragments that reach the ground are released, and so the start of their dark flight.
- **Ablation coefficient** $\sigma$ sets the mass lost per unit of energy received. It changes the final masses, and the release point of the dark flight only slightly ([model.md](model.md#thesis-results), sensitivity table).
- **Shape factor** $A$ and **drag coefficient** $\Gamma = C_D/2$ enter only through $K$, as the product $\Gamma A$. In dark flight they set the terminal speed ($\propto (\Gamma A)^{-1/2}$) and so how long a stone drifts in the wind. Of all the per-stone parameters, shape moves a stone furthest along the fall line (Towner et al. 2022).

## Bulk Density

The model needs the density of the body that entered the atmosphere. The closest measured quantity is the bulk density of recovered stones from **falls**. Finds have weathered: rust fills their pores, which lowers the measured porosity and grain density (Consolmagno et al. 2008, Sec. 2.1). The means below are from Macke's (2010) survey, which measured 642 stone falls with one method (glass beads for bulk volume, helium pycnometry for grain volume). They are averaged by meteorite where the thesis gives that row, otherwise by stone. For the carbonaceous chondrites, enstatite chondrites and achondrites they come from the journal papers on the same measurements, which list every meteorite: Macke et al. (2011, carbonaceous), Macke et al. (2010, enstatite) and Macke, Britt & Consolmagno (2011, achondrites).

Macke (2010) gives the standard error of the mean, not the spread between meteorites. For ordinary chondrites the spread (sd) is taken from Consolmagno et al. (2008, Table 1, falls). For all other stony classes the means and spreads are computed here from the per-meteorite values in the journal papers: the mass-weighted average of each meteorite's stones, then the mean and sd over the meteorites. Falls are used for the chondrites; for the achondrites falls and finds are pooled, because Macke, Britt & Consolmagno (2011) found that weathering does not significantly alter them.

| Class | Bulk density [kg/m³] | Grain density [kg/m³] | Porosity [%] | Sample |
|---|---|---|---|---|
| H | 3350 ± 180 | 3700 ± 120 | 9.4 ± 4.9 | 116 falls |
| L | 3290 ± 160 | 3570 ± 100 | 8.0 ± 4.7 | 122 falls |
| LL | 3170 ± 220 | 3510 ± 130 | 9.8 ± 5.5 | 33 falls |
| CI | 1570 | 2420 | 34.9 | 1 meteorite (Orgueil) |
| CM | 2180 ± 180 | 2870 ± 90 | 24.1 ± 6.9 | 10 falls (grain: 11) |
| CO | 2930 ± 300 | 3640 ± 90 | 19.4 ± 9.5 | 6 falls |
| CV | 3030 ± 300 | 3540 ± 120 | 14.6 ± 10 | 12 meteorites, 4 falls (CVo 2880 ± 250, CVr 3370 ± 130) |
| CR | 3130 ± 480 | 3430 ± 250 | 9.4 ± 8.3 | 7 meteorites, 2 falls |
| CK | 3000 ± 280 | 3550 ± 110 | 14.0 ± 8.8 | 7 meteorites, 1 fall (grain, porosity: 6) |
| C ungrouped | – | – | – | Individuals: Flensburg 1984, Tagish Lake 1640 |
| EH | 3570 ± 50 | 3680 ± 60 | 2.9 ± 1.6 | 5 falls |
| EL | 3560 ± 160 | 3650 ± 180 | 2.6 ± 2.3 | 6 falls (3500 ± 90 without Khairpur) |
| Aubrite | 2850 ± 220 | 3190 ± 40 | 10.5 ± 6.4 | 9 meteorites, 8 falls |
| Howardite | 2870 ± 140 | 3270 ± 60 | 12.0 ± 4.9 | 14 meteorites, 7 falls |
| Eucrite | 2840 ± 120 | 3190 ± 50 | 11.0 ± 4.7 | 31 meteorites, 17 falls |
| Diogenite | 3130 ± 150 | 3420 ± 50 | 8.4 ± 4.7 | 11 meteorites, 7 falls |
| Ureilite | 3210 ± 100 | 3350 ± 60 | 4.0 ± 4.0 | 10 meteorites, 1 fall |
| Iron | 7510 ± 190 | 7780 ± 70 | – | Bulk: iron falls (Ostrowski & Bryson 2019, from Macke 2010; 7080 with finds); grain: 7 iron falls in Macke (2010) |
| Pallasite | 4760 ± 100 | 4490 ± 530 | 0 ± 5 | 5 finds (Britt & Consolmagno 2003) |
| Mesosiderite | 4250 ± 20 | 4400 ± 360 | 3 ± 8 | 3 finds (Britt & Consolmagno 2003) |

**Reliability.** The ordinary chondrites (271 falls), HED and ureilites are well measured. Consolmagno et al. (2008) give means 2–4% higher for the ordinary chondrites (H 3420, L 3360, LL 3220), which is within one sd. The carbonaceous classes have few falls and a large spread, partly because the subgroups differ (oxidised CVs are 500 kg/m³ lighter than reduced ones). The CO falls (2930 kg/m³, 19% porous) are lighter and more porous than the CO finds (all 14 CO: 3060 kg/m³, 12%), as expected from weathering. Macke's (2010) summary table has the opposite: its "CO fall" row (3160 kg/m³, 5.7%) does not match the falls listed in Macke et al. (2011), while its "CO find" row equals them, so the two rows of that table appear swapped. Macke's (2010) summary table also disagrees with the journal paper for the EH falls (3460 against 3570 kg/m³; the thesis text itself gives 3560). The CI value rests on one meteorite. Liquid-immersion methods overstate the density of CI and CM meteorites (about 2200 kg/m³ for Orgueil) and must not be used. Macke (2010) calls bead-method bulk densities of irons and stony-irons unreliable. The iron value, 7510 kg/m³, is the mean of 10 stones from 7 iron falls; one of them (Nyaung, 6240 kg/m³, 19% porous) widens their spread to 490 kg/m³ against the quoted ±190. For the stony-irons the density depends on the metal fraction of the actual body; individual pallasites span 2530–7590 kg/m³.

**What the meteorite does not tell.** A meteorite is the strongest, most compact part of its meteoroid. The Almahata Sitta meteorites themselves are light for ureilites (2300 ± 200 kg/m³, 15–20% porous; Popova et al. 2011, Table 2), and from its fragmentation heights 2008 TC3 was estimated to be about 50% porous (Borovička & Charvát 2009; taken from the abstract as indexed, the paper was not opened). The densities here are therefore upper limits for weak, rubbly bodies, and a good estimate for the fragments that reach the ground.

## Strength

Fragmentation modelling of instrumentally observed falls gives the dynamic pressure $p = \rho_a v^2$ at each breakup. These pressures are one to three orders of magnitude below the laboratory strengths of the meteorites (tensile 20–40 MPa, compressive 100–200 MPa for ordinary chondrites; Borovička et al. 2020). The meteoroid breaks along cracks and weakly cemented contacts that a hand sample does not contain.

**Ordinary chondrites** fragment in two distinct phases (Borovička et al. 2020, 7 falls: H Košice and Križevci; L Jesenice, Žďár nad Sázavou and Renchen; LL Stubenberg and Hradec Králové):

| Phase | Dynamic pressure | Interpretation (Borovička et al. 2020) |
|---|---|---|
| First | 0.04–0.12 MPa (Žďár nad Sázavou 0.017 MPa) | Reassembled, weakly cemented material separates |
| Main | 0.9–5 MPa (Košice 0.96–5.7 MPa); from ~0.5 MPa in small meteoroids | Macroscopic cracks |
| Between | No gross fragmentation in 0.12–0.96 MPa in these 7 falls | – |

The values are per family: the seven falls do not show a difference between H, L and LL. Popova et al. (2011) found bulk strengths of 0.1 to ~1 MPa at the first breakup and 1–10 MPa at the strongest breakup for 13 falls of mixed classes. Their ordinary chondrites (Tables 3–4) span a wider range than the two phases: first breakups at 0.03–0.9 MPa (H: Příbram 0.9, Lost City 0.7, Peekskill 0.7, Morávka < 0.9, Grimsby 0.03; L: Innisfree 0.1, Park Forest 0.03, Jesenice 0.3) and maximum breakups at 1–7 MPa. The defaults keep the two phases of Borovička et al. (2020), which come from one consistent modelling of the light curves; Popova et al. compiled older analyses of mixed quality. Chelyabinsk (LL5), a body of about 20 m, was modelled with fragmentation starting at 0.2 MPa and tolerating higher pressures as the fragments got smaller, with the main disruption at 27 km (Popova et al. 2013). Most of it was destroyed at 1–5 MPa; some fragments broke again at 10–18 MPa, and the one large piece (~2 t) withstood 15 MPa (Borovička et al. 2015). Its meteorites have a compressive strength of about 330 MPa and a density of 3300 kg/m³ from X-ray tomography (Popova et al. 2013), within one sd of the LL mean. Chelyabinsk is far larger than the decimetre-to-metre bodies behind the family values, so it does not change them. Ceplecha et al. (1998, Table XVIII) grouped the fragmentation pressures of Prairie Network fireballs into categories from below 0.14 MPa to 1.2 MPa; fireballs without gross fragmentation mostly stayed below 1.2 MPa, with one exception that survived 5 MPa.

**Other classes** have one or two observed falls each:

| Class | Fall | First / early losses | Main fragmentation | Source |
|---|---|---|---|---|
| CM | Winchcombe (CM2) | ≤ 0.06 MPa minor; 0.08–0.1 MPa near-catastrophic | 0.1–0.5 MPa; peak 0.6 MPa | McMullan et al. (2024) |
| CM | Maribo (CM2) | 0.017 MPa | 0.25–4.3 MPa; max 5 MPa | Borovička et al. (2020, 2021) |
| C ungrouped | Flensburg (C1-ung) | ~0.025 MPa (~1% of mass) | 0.7–2 MPa | Borovička et al. (2021) |
| C ungrouped | Tagish Lake (C2-ung) | 0.3 MPa | 1.3 and 2.2 MPa | Popova et al. (2011) |
| Aubrite | 2024 BX1 / Ribbeck | 0.03 MPa minor; 0.11–0.12 MPa severe | 0.87–2.17 MPa | Spurný et al. (2024) |
| Ureilite | 2008 TC3 / Almahata Sitta | 0.2–0.3 MPa at 46–42 km | 0.9 MPa at 37 km, 1.3 MPa at 33 km | Popova et al. (2011); Borovička et al. (2015) |
| EL | Neuschwanstein (EL6) | 3.6 MPa | 6.0 and 9.6 MPa | Popova et al. (2011) |
| Eucrite (anomalous) | Bunburra Rockhole | 0.11 MPa | 0.74–0.9 MPa | Popova et al. (2011) |
| Iron | Zadzim (2026) | – | no fragmentation up to 5.2 MPa; large irons break only at ≳ 20 MPa | Borovička et al. (2026) |

Carbonaceous bodies do not show the two distinct ordinary-chondrite phases: they fragment over a wide range of pressures, all known falls in 0.1–0.5 MPa (McMullan et al. 2024). The four earlier carbonaceous falls (Tagish Lake, Maribo, Sutter's Mill, Flensburg; all more than a tonne) entered faster than 15 km/s, reached more than 1 MPa and lost far more than 99% of their mass. McMullan et al. define the pressure as $\Gamma\rho_a v^2$, so their values are lower than $\rho_a v^2$ by the factor $\Gamma$ (0.55–1).

Neuschwanstein is the outlier: its first breakup came at 3.6 MPa, above the main phase of most ordinary chondrites. Whether this holds for enstatite chondrites in general is not known from one fall. Bunburra Rockhole is an anomalous basaltic achondrite ("achondrite-anomalous" in Popova et al. 2011, "Euc-anom" in Borovička et al. 2015); its values stand in for the eucrites with that caveat. Strength values are `null` for CI, CO, CV, CR, CK, EH, howardites, diogenites and the stony-irons. `family_fallback` in the JSON suggests the closest class with observed falls (L for strong stones, CM for carbonaceous classes). This is a modelling choice, not a measurement.

## Ablation Coefficient

Two different quantities share the name, and their values differ by a factor of 3–40:

- **Intrinsic** $\sigma$: the mass loss of a single, unbroken body by surface evaporation and melting. Fragmentation models need this value, because they model the extra mass loss by fragmentation explicitly. Ceplecha & ReVelle (2005) found typical intrinsic values of 0.004–0.008 s²/km², independent of the fireball type; the canonical value is 0.005 s²/km² (= 0.005 kg/MJ = 5×10⁻⁹ s²/m²). Borovička's group uses this one value for all fragments and dust of all stony meteoroids, from cometary shower meteoroids to ordinary chondrites (Borovička et al. 2020, 2026). Winchcombe (CM2), Flensburg (C1-ung) and 2024 BX1 (aubrite) were modelled with it.
- **Apparent** $\sigma$: the value a single-body fit returns when it ignores fragmentation. It includes all fragmentation losses, so it is larger. Ceplecha et al. (1998, Table XVII and Sec. 5.2.1) give it per fireball type:

| Fireball type | Assumed material (Ceplecha et al. 1998) | Assumed meteoroid density [kg/m³] | Apparent $\sigma$ [s²/km²] | [s²/m²] | Ceplecha (1988) |
|---|---|---|---|---|---|
| Irons | Iron meteorites | 7800 | ≈ 0.07 | ≈ 7×10⁻⁸ | – |
| I | Ordinary chondrites | 3700 | 0.014 | 1.4×10⁻⁸ | 0.017 |
| II | Carbonaceous chondrites (CI, CM) | 2000 | 0.042 | 4.2×10⁻⁸ | 0.041 |
| IIIA | Regular cometary material | 750 | 0.10 | 1.0×10⁻⁷ | 0.10 |
| IIIB | Soft cometary material | 270 | 0.21 | 2.1×10⁻⁷ | 0.21 |

The type is defined from the end height of the fireball, not from the meteorite, so the apparent values are assigned to classes only where Ceplecha did so: type I to the ordinary chondrites, type II to the volatile-rich CI and CM (Ceplecha et al. propose that the most compact type II bodies reach the ground as CI and CM chondrites). The anhydrous carbonaceous classes (CO, CV, CR, CK) are as dense as ordinary chondrites, and their type is not known, so their apparent value is left `null`. The model should use the intrinsic value when fragmentation is modelled, as in the calibrated cases, and the apparent value only for a single body without fragmentation. The 1998 values are used; the 1988 table differs by 0.003 s²/km² for types I and II.

**Irons** do not follow the stony picture. They lose mass by shedding molten droplets rather than by fragmenting, and the constant intrinsic coefficient was abandoned for them (Borovička et al. 2026). The single-body fit of Zadzim gives 0.0228 s²/km²; a varying-$\sigma$ model needs 0.011–0.080. Bodies larger than about 10 cm settle near 0.023 s²/km² in the dense atmosphere; bodies smaller than 5 cm heat through and reach about 1 s²/km² near their end. Ceplecha et al.'s (1998) population value, ≈ 0.07 s²/km², averages over irons of all sizes; for a meteorite-dropping iron the Zadzim value is used. No values were found for stony-irons.

## Shape and Drag of Fragments

| Quantity | Value | Source |
|---|---|---|
| Shape factor $A$ of a sphere | 1.209 = $(9\pi/16)^{1/3}$ | Exact; Borovička et al. (2020) give 1.21 |
| Canonical $\Gamma A$ for stones in luminous flight | 0.8 | Borovička et al. (2020); Flensburg (2021) |
| $\Gamma A$ near the end of luminous flight | 0.5–1.0 ("spherical to cylindrical shapes"); Winchcombe 0.55 | McMullan et al. (2024) |
| $\Gamma A$ in other fits | 0.7 (2024 BX1, Zadzim) | Spurný et al. (2024); Borovička et al. (2026) |
| Hypersonic $C_D$ of a sphere | 0.92 ($\Gamma$ = 0.46) | Towner et al. (2022), after Masson et al. (1960) |
| $\Gamma$ of a symmetric body against Mach number | 0.580 (M 4), 0.632 (M 2), 0.504 (M 1), 0.441 (M 0.8), 0.328 (M 0.2) | Ceplecha (1987), Sec. 13 |
| Drag of irregular stones relative to a sphere | 1–2 times; most recovered stones close to a sphere | Towner et al. (2022), after Zhdan et al. (2007) |
| Best fit for Murrili (1.68 kg) | sphere, or a sphere with 0.75 times its drag | Towner et al. (2022) |
| Shape factor for a dark-flight Monte Carlo | $A \sim N(1.4,\ \sigma^2 = 0.33)$; main Winchcombe masses 1.4–1.5; one 16.5 g stone ~2.7 | McMullan et al. (2024) |

These values are for stones in general; no source gives shapes per class. The 2.9 kg Zadzim iron landed about 200 m from the prediction for a sphere, which Borovička et al. (2026) attribute to its irregular shape.

## Effect on the Hamburg Values

Hamburg (H4) uses a density of 3400 kg/m³, $\sigma$ = 4×10⁻⁹ s²/m², $K$ = 0.0046 and fragment drag factors of 1.0–2.0 times a sphere's $K$ (0.67–1.35 times its own $K$; [cases.md](cases.md), `data/hamburg_2018/case.json`).

- **Density.** H falls average 3350 ± 180 kg/m³ (Macke 2010) or 3420 ± 180 (Consolmagno et al. 2008). 3400 lies within both; no change is needed. Changing it to 3350 would raise $K$ by 1%.
- **Ablation.** 4×10⁻⁹ s²/m² is Brown et al.'s fit and close to the intrinsic 5×10⁻⁹. Because Hamburg's fragmentation is modelled explicitly, the intrinsic value is the right kind; the apparent type I value (1.4×10⁻⁸) would double-count the fragmentation. No change.
- **Shape–density coefficient.** $K$ = 0.0046 at 3400 kg/m³ means $\Gamma A$ = 1.04: above the canonical 0.8 and just above the 0.5–1.0 found at the ends of other fireballs. It is a fit to Hamburg's deceleration and can stay for the main body. For a fall without such a fit, the default would be $K = 0.8\,\rho_m^{-2/3}$, i.e. 0.0036 for an H chondrite.
- **Fragment drag.** The drag of each fragment (its shape) is drawn in units of a sphere's $K$ at the density of the case, $K_\mathrm{sphere} = \Gamma(4)\,A\,\rho_m^{-2/3}$ with Ceplecha's $\Gamma(4)$ = 0.58 and a sphere's $A$ = 1.209 ($\Gamma A$ = 0.70; `dynamics.sphere_shape_density_coefficient`). The key is `monte_carlo.fragment_drag_factor_sphere`, and the project's standard range for every fall is **1.0–2.0** (`fragment_drag_factor_vs_sphere` in `data/materials.json`). This matches the factor of 1 to 2 for irregular shapes in Towner et al. (2022) and the Novo Mesto range ([novo_mesto.md](novo_mesto.md)). DFN_darkflight draws $A \sim N(1.4, 0.15)$, about 1.2–1.6 against a sphere's 1.21, "the drag range of sphere to rounded brick"; its $C_D$ also rises with shape, so its total drag range is wider than $A$ alone.
  - *Why sphere units (issue #43).* The range used to be a factor on the $K$ of the case's meteoroid (`fragment_drag_factor`). The luminous $K$ describes the main body in hypersonic flow, not the shapes of its stones, and it differs between falls, so the same factor gave different shapes: 0.67–1.33 × $K$ was 0.99–1.97 times a sphere for Hamburg ($K$ = 1.48 × sphere), but 0.76–1.52 for Košice ($K$ = 1.14 × sphere) and 0.67–1.33 for Žďár nad Sázavou ($K$ ≈ sphere). In sphere units every fall draws the same physical shapes. A run turns the range into a factor on the meteoroid's own $K$ (`FallUncertainty.fragment_drag_range`: × $K_\mathrm{sphere}/K$), so Hamburg now draws 0.67–1.35 × $K$, Košice 0.88–1.75 × $K$ and Žďár 1.0–2.0 × $K$. Stones of a release point have a sphere's $K$ unless their case gives another; a given $K$ is converted the same way. The old key is still read, with a warning, as a factor on the case's $K$.
  - *Low-drag option (assumption, not the default).* Two published cases fall below the range: Murrili was matched best with 0.75 times a sphere's drag (Towner et al. 2022), and the hypersonic $C_D$ of 0.92 gives $\Gamma A$ = 0.56, 0.8 times a sphere's. A fall that should also sample low-drag orientations could use `fragment_drag_factor_sphere: [0.75, 2.0]`. This lower end is an assumption and is not used by any case.
  - Below Mach 4 the factor multiplies Ceplecha's $\Gamma(M)$, as in review finding R17.
- **Strength.** The calibrated Hamburg case releases fragments at observed heights, so it does not use these strengths. The thesis value of 0.3–0.7 MPa lies in the gap (0.12–0.96 MPa) where the seven ordinary-chondrite falls of Borovička et al. (2020) showed no gross fragmentation. A fall without observed flares should start from the two phases instead: 0.04–0.12 MPa for the first and 0.9–5 MPa for the main breakups.

## What Is Not Known

- Fragmentation strengths of CI, CO, CV, CR, CK, EH, howardites, diogenites, pallasites and mesosiderites: no modelled fall was found. The one or two falls behind the CM, C-ungrouped, EL, eucrite, aubrite and ureilite values may not be typical of their class.
- Whether achondrites and enstatite chondrites show the two ordinary-chondrite phases: 2024 BX1 did, with a much more severe first phase.
- Apparent ablation coefficients for classes other than ordinary and carbonaceous chondrites.
- The density of the meteoroid as opposed to its meteorites, for porous or rubbly bodies (2008 TC3).
- Shapes per class: all drag guidance is for stones in general.
- Bulk densities of irons and stony-irons measured on falls with a reliable method.

## Using the File

Look the class up in `aliases` (for example "H4 ordinary chondrite", "L5-6", "CM2", "Iron, IIAB", "Euc"), first exactly and then ignoring case, and read its entry in `classes`. "HED" without a subclass maps to howardite. All values are SI: kg/m³, Pa and s²/m². Densities and porosities are `[mean, sd]`; strengths and the intrinsic ablation coefficient are `[low, high]`. `null` means no verified value, and a `null` inside a range means unbounded or unknown (iron: at least 20 MPa). Values given in a fall's `case.json` take precedence. Each entry carries its sources, and `not_opened` lists the references that were cited only second-hand.

### How MeteorFall Applies It

`meteorfall.materials.material_class` looks the class up (also stripping the petrologic type: "H5/6" is H). A case takes from it only what its `case.json` does not give, for the meteoroid and for the stones of each release point:

| Model property | Default from the class | If the class has no value |
|---|---|---|
| Bulk density | Mean bulk density | The `family_fallback` class, else 3400 kg/m³ |
| Ablation coefficient | Geometric mean of the intrinsic range (5e-9 s²/m² for stones) | The class's apparent value (irons: 2.28e-8), else the fallback class, else 4e-9 s²/m² |
| Strength | Geometric mean of the **main**-fragmentation range (H, L, LL: 2.1 MPa), or its lower bound if open (irons: 20 MPa) | The fallback class, else 1 MPa |
| $K$ | A sphere's $K$ at that density; each stone's shape is the Monte Carlo drag factor (`fragment_drag_factor_sphere`, relative to a sphere) | |

The single strength of the thesis model stands for the main breakup, which releases the stones; the weak first phase sheds little mass and is better given as an event. The report lists every value taken by default and where it came from (section 7, Material). `Case.defaults_used()` returns the same list.

## References

- Borovička, J., Spurný, P., & Shrbený, L. (2020). Two strengths of ordinary chondritic meteoroids as derived from their atmospheric fragmentation modeling. *AJ* 160, 42. doi:10.3847/1538-3881/ab9608 (arXiv:2006.07080).
- Borovička, J., Spurný, P., Shrbený, L., & Żmija, M. (2026). The 2026 iron meteorite fall near Zadzim (Poland) and atmospheric ablation of iron meteoroids. Accepted in *A&A*. arXiv:2611.32268.
- Borovička, J., Bettonvil, F., Baumgarten, G., et al. (2021). Trajectory and orbit of the unique carbonaceous meteorite Flensburg. *MAPS* 56, 425. doi:10.1111/maps.13628 (arXiv:2101.02177).
- Borovička, J., Spurný, P., & Brown, P. (2015). Small near-Earth asteroids as a source of meteorites. In *Asteroids IV*, Univ. of Arizona Press. doi:10.2458/azu_uapress_9780816532131-ch014 (arXiv:1502.03307).
- Britt, D. T., & Consolmagno, G. J. (2003). Stony meteorite porosities and densities: A review of the data through 2001. *MAPS* 38, 1161–1180. doi:10.1111/j.1945-5100.2003.tb00305.x.
- Ceplecha, Z. (1987). Geometric, dynamic, orbital and photometric data on meteoroids from photographic fireball networks. *Bull. Astron. Inst. Czechosl.* 38, 222.
- Ceplecha, Z., & ReVelle, D. O. (2005). Fragmentation model of meteoroid motion, mass loss, and radiation in the atmosphere. *MAPS* 40, 35–54. doi:10.1111/j.1945-5100.2005.tb00363.x.
- Ceplecha, Z., Borovička, J., Elford, W. G., ReVelle, D. O., Hawkes, R. L., Porubčan, V., & Šimek, M. (1998). Meteor phenomena and bodies. *Space Sci. Rev.* 84, 327–471. doi:10.1023/A:1005069928850.
- Ceplecha, Z. (1988). Earth's influx of different populations of sporadic meteoroids from photographic and television data. *Bull. Astron. Inst. Czechosl.* 39, 221.
- Consolmagno, G. J., Britt, D. T., & Macke, R. J. (2008). The significance of meteorite density and porosity. *Chemie der Erde* 68, 1–29. doi:10.1016/j.chemer.2008.01.003.
- Flynn, G. J., Consolmagno, G. J., Brown, P., & Macke, R. J. (2018). Physical properties of the stone meteorites: Implications for the properties of their parent bodies. *Chemie der Erde / Geochemistry* 78(3). doi:10.1016/j.chemer.2017.04.002 (background; accepted manuscript on NTRS, without its tables).
- Macke, R. J., Britt, D. T., & Consolmagno, G. J. (2011). Density, porosity, and magnetic susceptibility of achondritic meteorites. *MAPS* 46, 311–326. doi:10.1111/j.1945-5100.2010.01155.x.
- Macke, R. J., Consolmagno, G. J., Britt, D. T., & Hutson, M. L. (2010). Enstatite chondrite density, magnetic susceptibility, and porosity. *MAPS* 45, 1513–1526. doi:10.1111/j.1945-5100.2010.01129.x.
- Macke, R. J., Consolmagno, G. J., & Britt, D. T. (2011). Density, porosity, and magnetic susceptibility of carbonaceous chondrites. *MAPS* 46, 1842–1862. doi:10.1111/j.1945-5100.2011.01298.x.
- Macke, R. J. (2010). *Survey of meteorite physical properties: density, porosity and magnetic susceptibility.* PhD thesis, University of Central Florida. https://stars.library.ucf.edu/etd/1638
- McMullan, S., Vida, D., Devillepoix, H. A. R., et al. (2024, online 2023). The Winchcombe fireball – that lucky survivor. *MAPS* 59, 927–947. doi:10.1111/maps.13977 (arXiv:2303.12126).
- Ostrowski, D., & Bryson, K. (2019). The physical properties of meteorites. *PSS* 165, 148. doi:10.1016/j.pss.2018.11.003 (accepted manuscript).
- Popova, O. P., Jenniskens, P., Emel'yanenko, V., et al. (2013). Chelyabinsk airburst, damage assessment, meteorite recovery, and characterization. *Science* 342, 1069–1073. doi:10.1126/science.1242642 (main text; the supplementary material was not available).
- Popova, O., Borovička, J., Hartmann, W. K., et al. (2011). Very low strengths of interplanetary meteoroids and small asteroids. *MAPS* 46, 1525–1550. doi:10.1111/j.1945-5100.2011.01247.x.
- Spurný, P., Borovička, J., Shrbený, L., Hankey, M., & Neubert, R. (2024). Atmospheric entry and fragmentation of small asteroid 2024 BX1. *A&A* 686, A67. doi:10.1051/0004-6361/202449735 (arXiv:2403.00634).
- Towner, M. C., Jansen-Sturgeon, T., Cupák, M., et al. (2022). Dark-flight estimates of meteorite fall positions: issues and a case study using the Murrili meteorite fall. *PSJ* 3, 44. doi:10.3847/PSJ/ac3df5 (arXiv:2108.04397).

Cited second-hand only (not opened): Borovička & Charvát (2009), *A&A* 507, 1015; Zhdan et al. (2007).

## Revisions

- 2026-12-03: first version.
- 2026-12-04: apparent ablation coefficients taken from Ceplecha et al. (1998) instead of Ceplecha (1988): type I (H, L, LL) 1.7×10⁻⁸ → 1.4×10⁻⁸ s²/m², type II (CI, CM) 4.1×10⁻⁸ → 4.2×10⁻⁸. Carbonaceous densities recomputed from the per-meteorite values of Macke et al. (2011): CM (now falls only) 2200 ± 180 → 2180 ± 180 kg/m³, grain 2920 ± 140 → 2870 ± 90, porosity 24.7 ± 6.9 → 24.1 ± 6.9%; CO 3160 ± 290 → 2930 ± 300, grain 3350 ± 100 → 3640 ± 90, porosity 5.7 ± 10.3 → 19.4 ± 9.5%; CV spreads 310 → 300, 140 → 120, 10.7 → 10.1; CR grain 3440 ± 240 → 3430 ± 250, porosity sd 8.2 → 8.3; CK spreads 290 → 280, porosity 9.5 → 8.8; CI unchanged. Chelyabinsk (Popova et al. 2013) added to the LL notes and the iron population of Ceplecha et al. (1998) to the iron notes; their values unchanged.
- 2026-12-04 (second check): enstatite chondrite densities from Macke et al. (2010) and achondrite densities from Macke, Britt & Consolmagno (2011), with real spreads: EH 3460 ± 160 → 3570 ± 50 kg/m³, EL 3560 ± 150 → 3560 ± 160, aubrite 2900 ± 220 → 2850 ± 220, howardite 2850 ± 140 → 2870 ± 140, eucrite 2840 ± 160 → 2840 ± 120, diogenite 3100 ± 130 → 3130 ± 150, ureilite 3220 ± 90 → 3210 ± 100 (grain densities and porosities in the table). Strengths from Popova et al. (2011): EL null → first 3.6 MPa, main 6.0–9.6 MPa; eucrite null → 0.11 / 0.74–0.9 MPa; ureilite first null → 0.2–0.3 MPa, main 0.9 → 0.9–1.3 MPa; C ungrouped first 0.025 → 0.025–0.3 MPa, main 0.7–2.0 → 0.7–2.2 MPa. Iron bulk density 7500 ± 200 → 7510 ± 190 kg/m³ (Ostrowski & Bryson 2019).
