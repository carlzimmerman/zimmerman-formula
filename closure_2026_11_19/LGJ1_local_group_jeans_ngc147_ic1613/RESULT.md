# LGJ1 RESULT: full-profile Jeans modelling of row 36's Local Group pair. NGC 147 PASSES, FRAGILE; IC 1613 STILL FAILS LOW (stars and gas, no bracket rescues it)

2026-11-19. TEST lane under `FROZEN_CRITERIA.md` (sha256 in `FROZEN_CRITERIA.sha256`, written before any script), with
amendments A1-A4 in `AMENDMENTS.md`. Not blind (author had read RB36 and the source tables). Adopts nothing, relabels no
lane, changes no scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component,
never a particle. Footings canonical / alt, never pooled. Form B: no external field. Not committed (lane rules).
Run: `OMP_NUM_THREADS=1 python3 -I -B lgj1.py` (47 s, < 1 GB) -> `lgj1.out`, `lgj1.json`; `--mutate` -> `lgj1_MUTATE.*`.

## Which reading carries the words

The frozen primary geometry (circularised radii) **fails KA5**: Newton with Geha's own photometry gives M/L_V 3.17 / 3.34
for NGC 147 / NGC 185 against Geha's axisymmetric 4.24 / 4.57 (27 % off; limit 25 %). Under the frozen rule every word of
that reading is **NO VERDICT** (its numbers are in `lgj1.out` and differ from the A3 numbers by <= 0.021 dex). The frozen
"major-axis radii" bracket passes KA5 (4.25 / 3.80). **A3** (post hoc, disclosed: adopted after the KA5 failure and one
data line) reads the words with major-axis radii and keeps the circularised geometry as a bracket. All words below are A3.

## Lead (form B, Delta_J = log of the scale on the predicted V_rms^2 profile; s_J includes 0.15 dex Upsilon and distance)

| object | B canonical: Delta_J, s, D+2s | B alt | word can / alt | RB36 single radius can / alt |
|---|---|---|---|---|
| NGC 147 (17 bins to 14.7') | -0.129, 0.091, +0.053 | -0.165, 0.090, +0.016 | **PASSES, FRAGILE / PASSES, FRAGILE** | -0.164 / -0.196 |
| IC 1613 stars (MUSE F1-F3) | -0.509, 0.097, -0.315 | -0.547, 0.097, -0.353 | **STILL FAILS LOW / STILL FAILS LOW** (no bracket flips) | -0.389 / -0.433 |
| IC 1613 gas (Oh 2015 curve) | -0.764, 0.049, -0.666 | -0.800, 0.049, -0.703 | **STILL FAILS LOW / STILL FAILS LOW** (no bracket flips) | (RB36 HI read: -0.50 to -0.79) |
| control NGC 185 (14 bins) | +0.151, 0.096, +0.344 | +0.117, 0.095, +0.308 | PASSES, FRAGILE (beta +0.5 only) | +0.091 / +0.064 |
| control Fornax (861 members, 8 bins) | +0.048, 0.083, +0.215 | +0.008, 0.083, +0.174 | PASSES, FRAGILE (beta +0.5 only) | +0.063 / +0.025 |

Twins (same machinery): Newton FAILS HIGH for every stellar profile (NGC 147 +0.48, IC 1613 stars +0.28, NGC 185 +0.61,
Fornax +1.09) and its shape fails for three of four; constant-a0 MOND tracks form B within 0.05 dex (NGC 147 -0.176
PASSES at D+2s +0.004; IC 1613 -0.559 STILL FAILS LOW; gas -0.812).

**NGC 147.** With Crnojevic's composite light (M_V -16.4 at 676 kpc), SFH Upsilon_V 1.17 and the full V_rms profile, form B
predicts a flat V_rms of 22-24 km/s against an observed 17-25; shape p 0.56. It flips to STILL FAILS LOW under beta +0.5
(which the profile rejects: p 6e-9), [M/H] -0.71 (D+2s -0.007 / -0.044) and, on alt only, the 712 / 734.5 kpc distances.
Geha's own steeper photometry lifts it to +0.09 / +0.06. The outer bins (tidal-flag ranges |x| <= 10' and <= 4') change
nothing (-0.135, -0.156). EFR1's "0.17 dex below Newton" does not survive the profile model: Newton needs 3x the SFH mass
(+0.48 FAILS HIGH), as Geha's dynamical M/L_V 4.2 already said.

**IC 1613.** Stars: B predicts V_rms 18-20 km/s rising outward; MUSE gives 12.1, 10.4, 9.0 falling. Every bracket stays
LOW: beta -0.5 is closest (-0.439, D+2s -0.039, shape p 2e-13), dropping F1 makes it worse (-0.598), the light gas
brackets give -0.41 / -0.46, Hunter's short scale -0.43. The profile shape fails for every law and beta except +0.5
(p 0.07), so the central field (young stars, HI hole) is the odd point, and removing it deepens the deficit. Gas: B
predicts V_c 40-42 km/s at 2-2.7 kpc against 18-21 observed; no bracket comes within 0.47 dex (extra pressure from the
maps -0.58, i 39 -0.62); the curve needs i = 18.0 / 17.2 deg (published 32-53 deg). Newton reads the HI curve at -0.07
(PASSES) but the stars at +0.28 (FAILS HIGH): the two tracers disagree under Newton and agree (both far low) under B.

## One-sidedness

Profile minus RB36 single-radius Delta (A3, can / alt): NGC 147 +0.035 / +0.031, IC 1613 -0.120 / -0.114, NGC 185 +0.060 /
+0.053, Fornax -0.015 / -0.017. The method does not lift the low rows selectively; no control moves into FAILS HIGH.

## Known answers and mutation

KA1 Plummer Jeans 1e-4; KA2 deep-MOND virial 7e-4; KA3 Sersic deprojection 3e-5 (exact Abel, A1; Prugniel-Simien failed
4.3 %); KA4 exact ring disc 0.3 % (A2; the frozen softened sum failed 21 %, kept as the "thick disc" bracket); KA5 see
above; KA6 SFH Upsilon to 5e-6; KA7 Fornax global sigma 11.56 +- 0.28 vs LVD 12.1 (4.5 %).
MU3 (V_rms x 1.5) moves Delta_J by +0.352 exactly and flips NGC 147 / NGC 185 / Fornax to FAILS HIGH: BITES. MU2 (Newton in
B's slot) flips every word: BITES. MU1 (radii shuffled) BITES weakly: shape p falls (Fornax 0.13 -> 0.003, IC 1613 4e-4 ->
9e-6, NGC 147 0.56 -> 0.14) but no level word changes; the observed profiles are nearly flat, so the shape test has
little power. MU1 / MU3 do not touch the gas curve.

Hand estimate: NGC 147 about -0.1, PASSES, FRAGILE: HIT. IC 1613 stars about -0.3, FRAGILE: MISS (deeper, -0.51, and
robust). Gas about -0.5, i 39 no rescue: HIT (deeper, -0.76). Controls PASS: HIT. Newton NGC 147 near or below 0: MISS (+0.48).

## Row 36 (two Local Group objects only; DF2 / DF4 not in scope)

Full-profile modelling **moves NGC 147 out of LOW on both footings (FRAGILE: [M/H] -0.71 on both, distance on alt, and a
beta the data reject)** and **keeps IC 1613 low on two independent tracers with no bracket rescuing it**, deeper than the
single-radius reading. Row 36 keeps a Local Group object: IC 1613.

## Inputs and limits

Geha et al. 2010 (arXiv 0911.3654) Tables 3-5 (`inputs/geha2010_major_axis.csv`, parsed from the TeX); Crnojevic et al.
2014 (arXiv 1409.7065) Tables 1-2; Taibi et al. 2024 MUSE IC 1613 (on disk, arXiv source) Tables 1, 3, 4 and the observing
log; Oh et al. 2015 VizieR J/AJ/149/180 rotdmbar (on disk from LTH1); LITTLE THINGS IC 1613 NA moment-0 / moment-2 maps;
Walker et al. 2023 M2FS catalogue (on disk); LVD rows; Weisz 2014 SFH x E-MILES. Downloads in `_external_data/lgj1/`
(41 MB, SHA256SUMS). Limits: spherical Jeans, constant beta, mass follows light; V_rms bins compared at a point radius (no
strip or field averaging); Geha's x is the major-axis distance; MUSE fields treated as major-axis distances; IC 1613's gas
enters the stellar model as a spherical enclosed mass; the gas law is algebraic on the in-plane g_N; Oh's curve is used as
published (drift-corrected); Fornax rotation neglected; IC 1613 distance error (14 kpc) chosen here (A4).
