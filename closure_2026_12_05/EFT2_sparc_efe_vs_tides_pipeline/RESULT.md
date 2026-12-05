# EFT2 RESULT: the pasted external-field-versus-tides pipeline on SPARC: UNDECIDED (collinearity) on every footing

2026-12-05. **POST HOC, information only** (EFT1's slopes were seen before this lane). It changes no row or gate word,
adopts nothing, and adopts no reading of the frame question. kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Cold dark energy is a gravitating field component, never a particle.

Commits: inventory cc2e2a3127; FROZEN_CRITERIA.md b193446f6b (alone); code and known answers 343ca58d91; forecast
0d8bbf75f4; data run and plots 10a5e2d1a5. No departures. Outputs in `outputs/`; how to run in `README.md`.

## 1. Cut flow (identical on the three footings)

175 SPARC galaxies -> 163 (quality 1-2) -> 149 (i > 30 deg) -> 123 (placed inside 40 Mpc, all matched to a KT2017 galaxy) ->
**57** (at least 5 outer points with g_bar < a0). 12 are group members; 31 carry Chae et al.'s published field.
**Every one of the 57 has T_i < 0.05** (median 10^-4.3): by the pasted threshold, tides are negligible for the whole sample.

## 2. The environment (INVENTORY.md)

- Neighbours: KT2017 galaxies inside 45 Mpc plus Tully 2015 nests beyond (already on disk; the owner's fetch GO of
  19:22 UTC was not used). Tully 2015's distances are velocity-based at H0 = 100, its luminosities include the completeness
  factor, and Mlum is a power law of luminosity (all measured from the files).
- **Collinearity of the pasted e and T: r = +0.813, VIF 2.95** (r = +0.893 without the R_max / g_obs(R_max) factor).
- Distance Monte Carlo: sigma(log e) 0.059 dex against a spread of 0.603 (reliability 0.96).
- The field converges by 50 Mpc: the 50 and 150 Mpc fields differ by median -0.007 dex. KT2017 alone correlates +0.987
  with the combined field. The far field is small, and it points away from the Milky Way (median cosine -0.83), a selection
  and geometry effect.
- **The uniform-field estimates disagree:**
  - Tully 2015 alone vs the combined field: r = +0.46.
  - Chae's published field vs the catalogue's: Spearman -0.03, and Chae's is 1.43 dex higher (missing baryons).
  - Distance errors are small. What is uncertain is which masses and which catalogue.

## 3. Forecast per formula (`outputs/forecast.out`; canonical, alt and 1.2e-10 within a few per cent)

| field (N) | formula | mean predicted deficit | planted b_EFE | bootstrap sigma | abs(b)/sigma | chance of clearing 3 sigma |
|---|---|---|---|---|---|---|
| catalogue baryons (57) | (a) angle average | -0.0001 dex | -0.0002 | 0.042 | 0.01 | 0.1 % |
| | (b) 1-D on actual fields | -0.012 | -0.0116 | 0.042 | 0.27 | 0.2 % |
| | (c) Chae+2020 eq. 6 | -0.001 | -0.0030 | 0.042 | 0.07 | 0.1 % |
| Chae maxclu (31) | (a) / (b) / (c) | -0.002 / -0.047 / -0.009 | -0.004 / -0.064 / -0.020 | 0.19 | 0.02 / 0.34 / 0.10 | 0 % |
| boosted (upper bracket, 57) | (a) / (b) / (c) | -0.038 / -0.097 / -0.051 | -0.087 / -0.079 / -0.109 | 0.046-0.050 | 1.7 / 1.7 / 2.2 | 9 % / 11 % / 22 % |

- **On the bare law's own baryonic field, no formula gives the test power**, at most 0.27 sigma.
- The formula matters. (b) predicts about 10x the deficit of (c) and 50-100x that of (a). With Chae's field, (b) gives
  -0.047 dex, near the coordinator's -0.075 at g_N / a0 = 0.03. Even so, |b| / sigma is 0.34 at N = 31.
- Only running the boosted (total-mass) field through the bare law, which that law does not do, reaches 2 sigma, and it
  clears 3 sigma in 22 % of trials at best.
- Pure-tide plants:
  - A plant in log T loads on b_tidal, as least squares requires.
  - A plant in linear T leaks onto b_EFE: -0.21 sd (baryons), -1.4 sd (boosted).
  - So a tidal signal of the wrong functional form can appear as an e slope.
- Form B SWEEP projects b_EFE = -0.177 (canonical) / -0.189 (alt), with 6 members moved.

## 4. Regression table (`outputs/data.out`; b per dex; bootstrap 5,000)

| footing | field | N | b_EFE | b_tidal | r / VIF | e-only, T < 0.05 | word |
|---|---|---|---|---|---|---|---|
| **canonical** | **catalogue, baryons (PRIMARY)** | 57 | **+0.065 +- 0.039** (z +1.68) | **-0.072 +- 0.022** (z -3.31) | 0.81 / 2.95 | -0.037 +- 0.022 (57) | **UNDECIDED (collinearity)** |
| canonical | catalogue, boosted | 57 | +0.054 +- 0.037 | -0.067 +- 0.021 | 0.80 / 2.79 | -0.007 +- 0.034 (48) | UNDECIDED (collinearity) |
| canonical | Chae maxclu | 31 | -0.312 +- 0.166 (z -1.88) | -0.049 +- 0.017 (z -2.80) | -0.06 / 1.00 | -0.292 +- 0.157 | NO UNIFORM-FIELD SLOPE ONCE TIDES ARE CONTROLLED (FOLLOWS TIDES) |
| canonical | Chae noclu | 31 | -0.315 +- 0.161 (z -1.96) | -0.052 +- 0.018 | -0.13 / 1.02 | -0.269 +- 0.151 | NO UNIFORM-FIELD SLOPE ... (FOLLOWS TIDES) |
| canonical | Tully 2015 only | 57 | +0.098 +- 0.059 | -0.109 +- 0.039 | 0.67 / 1.83 | -0.030 +- 0.032 | NO UNIFORM-FIELD SLOPE ... (FOLLOWS TIDES) |
| canonical | KT2017 only | 57 | +0.055 +- 0.040 | -0.064 +- 0.021 | 0.82 / 3.00 | -0.041 +- 0.022 | UNDECIDED (collinearity) |
| alt | catalogue, baryons | 57 | +0.067 +- 0.039 (z +1.73) | -0.072 +- 0.022 (z -3.31) | 0.81 / 2.95 | -0.036 +- 0.023 | UNDECIDED (collinearity) |
| alt | Chae maxclu | 31 | -0.314 +- 0.167 | -0.048 +- 0.017 | | | NO UNIFORM-FIELD SLOPE ... (FOLLOWS TIDES) |
| 1.2e-10 | catalogue, baryons | 57 | +0.067 +- 0.039 (z +1.74) | -0.072 +- 0.022 (z -3.32) | 0.81 / 2.95 | -0.035 +- 0.023 | UNDECIDED (collinearity) |
| 1.2e-10 | Chae maxclu | 31 | -0.314 +- 0.167 | -0.048 +- 0.017 | | | NO UNIFORM-FIELD SLOPE ... (FOLLOWS TIDES) |

Every other alt and 1.2e-10 row agrees with its canonical row to within 0.006 in b. **FIT, free Upsilon (no word):**
primary +0.048 +- 0.024 / -0.048 +- 0.014; Chae -0.13 +- 0.10 / -0.027 +- 0.009.

**Matched-control split (no word):** for the catalogue field, 15 high-e galaxies (all with T < 0.05) were matched to 15
low-e galaxies. Delta(high) - Delta(matched low) = **-0.051 +- 0.044 dex** (all three footings alike). For Chae's field,
8 high-e galaxies against 9 low-e: -0.094 +- 0.069 dex. Plot (c) shows the high-e stack about 0.05 dex below the low-e stack
between 0.5 and 0.9 R_max, with overlapping 68 % bands.

## 5. The verdict by the numeric rules

**PRIMARY: UNDECIDED (collinearity), on canonical, alt and 1.2e-10.** Rule (i) does not hold:
- the joint b_EFE is positive;
- the e-only fit inside T < 0.05 (the whole sample) is -0.037 +- 0.022, i.e. 1.6 sigma.

The frozen collinearity line (|r| > 0.8) is crossed at r = +0.813, as the inventory predicted. The coefficients split
across the collinear pair in the usual way: b_EFE is +1.7 sigma and b_tidal is -3.3 sigma, and their bootstrap cloud lies
along an anti-correlated ridge (plot b).

On Chae's field (separable, VIF 1.0, N = 31) the word is NO UNIFORM-FIELD SLOPE ONCE TIDES ARE CONTROLLED (FOLLOWS TIDES),
with b_EFE at -1.9 sigma, just short of the 2-sigma line.

## 6. What it means, at equal strength

- **P1, the bare law:**
  - **On the catalogue's baryonic field it predicted no measurable slope in any formula.** The forecast gave a 0.1-0.2 %
    chance of 3 sigma, so the verdict cannot cut against it. The data's b_EFE (+0.065 +- 0.039) sits 1.8-2.0 sigma above
    the three formulas' predicted -0.0002 to -0.012.
  - On Chae's field the observed b_EFE (-0.31 +- 0.17) has the bare law's sign. It is 5x formula (b)'s -0.064 and 1.5 sigma
    from it.
  - The two fields give **opposite-signed** slopes (+1.7 sigma and -1.9 sigma). The sample does not measure an
    external-field slope, because it does not have one agreed external field.
- **P2, form B, REST:** predicts no deficit. That is consistent with every word, and with the e-only and matched-split
  numbers within 1.6 and 1.2 sigma.
- **P2, form B, SWEEP:** its projected b_EFE of -0.18 / -0.19 sits **6.2 / 6.6 sigma** below the primary data slope. This
  repeats FCG1's member result (SPARC group members keep their boost) through a different regressor. The adopted theory
  does not choose between REST and SWEEP, and this lane does not choose.
- **P3, strong equivalence:** predicts b_EFE = 0 at fixed tides, with b_tidal free.
  - Primary: b_EFE is +1.7 sigma from zero (collinear).
  - Chae's field: b_EFE is -1.9 sigma from zero.
  - Neither reaches 2 sigma. The negative tidal loading (-3.3 / -2.8 sigma) is allowed under P3.
- **What cuts against the framework's side:**
  - SWEEP's projection, at 6.2-6.6 sigma.
  - The outer residuals load on the tidal proxy (-2.8 to -3.3 sigma) on every field, where the bare law and form B have no
    tidal term. Every T < 0.05, so the size of the effect is not tidal in the pasted sense: a 0.05 dex drop across about
    2 dex of T. Behind it may be another environmental covariate, such as M/L, gas content or distance.
- **What cuts against the strong-equivalence side:**
  - Chae's field: b_EFE at -1.9 sigma with tides controlled and separable, short of the 2-sigma line, at N = 31.
  - The matched split: -0.05 to -0.09 dex at 1.2-1.4 sigma.
  - Both are below every frozen line.

## 7. What a wider catalogue would add

- **The far field is no longer missing, and it changes little.** The 50-150 Mpc shells move log e by under 0.01 dex
  (median), and the near field sets the ranking.
- **A wider catalogue would not fix the two real problems:**
  1. **Collinearity.** Near neighbours set both e and T.
  2. **The field's model uncertainty.** Catalogue baryons vs Chae's missing-baryon-corrected field agree at Spearman
     -0.03, and the two give opposite-signed slopes.
- **What would help:**
  - galaxies whose environment separates e from T: a strong uniform field from a distant massive structure with no close
    neighbour, which is rare in a 40 Mpc volume;
  - a measured, not modelled, missing-baryon budget;
  - curves reaching g_N near e (EFT1 NEEDS.md, N5);
  - more galaxies passing the pasted cut, which keeps 57 of 123 in volume.

## 8. Compute

Each mode under 35 s, one process, `nice -n 17`, under 1 GB. Free memory 93-94 % before every run. Free disk above the
154 GB floor. work/ holds only the run arguments and a copy of the first data.out (git-ignored).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
