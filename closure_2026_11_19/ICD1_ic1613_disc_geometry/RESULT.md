# ICD1 RESULT: IC 1613's stars as a thick oblate disc. The disc geometry lifts the deficit by +0.16 dex, but IC 1613 STILL FAILS LOW, FRAGILE, on both footings, and no disc shape reproduces the falling V_rms

2026-11-19. TEST lane under `FROZEN_CRITERIA.md` (sha256 in `FROZEN_CRITERIA.sha256`, written before any script), with
amendments A1-A3 in `AMENDMENTS.md`, all made before any data were run. Not blind. The lane adopts nothing, relabels no
lane and changes no scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field
component, never a particle. Canonical and alt footings are never pooled. Form B has no external field. Nothing committed.

How to run: `OMP_NUM_THREADS=1 python3 -I -B -W ignore icd1.py` (281 s, < 1 GB) writes `icd1.out` and `icd1.json`. Adding
`--mutate` writes `icd1_MUTATE.*`. Downloads are in `_external_data/icd1/` (30 MB): Kirby 2014 per-star velocities
(VizieR J/MNRAS/439/1015), and the arXiv sources of Leaman 2012 and Leung 2021.

## Which reading carries the words

Under the frozen rule every word is NO VERDICT, because two frozen known-answer checks fail:
- KA1-gas fails. IC 1613's HI hole cannot be built from centred Gaussians (enclosed-mass error 181 %).
- KA6 fails, by 5.07 % against a 5 % limit.

The words below are read under A1 + A2. In that reading every check passes: KA1-KA4, rings, KA6 (A2), and KA5. KA5
recovers LGJ1's spherical results to within 0.010 dex (IC 1613 -0.509 / -0.546 against LGJ1's -0.509 / -0.547).

## IC 1613 (MUSE F1-F3; Model A is JAM-type, q 0.45, i 42.2, beta_z 0)

| law | Delta_J | s | D+2s | word |
|---|---|---|---|---|
| B canonical | -0.347 | 0.131 | -0.086 | **STILL FAILS LOW, FRAGILE** (flipped only by q 0.30) |
| B alt | -0.384 | 0.131 | -0.123 | **STILL FAILS LOW, FRAGILE** (flipped only by q 0.30) |
| Newton | +0.367 | 0.136 | +0.639 | FAILS HIGH |
| MOND 1.2e-10 | -0.396 | 0.131 | -0.134 | STILL FAILS LOW |
| Model B (vertical equilibrium), B canonical / alt | -0.433 / -0.469 | 0.086 | -0.261 / -0.297 | STILL FAILS LOW |
| Model B, Newton | +0.174 | 0.112 | +0.398 | PASSES |

- **Size of the lift.** Against LGJ1's spherical model the disc lifts Delta_J by +0.162 / +0.163. Almost all of the lift
  comes from flattening plus inclination: the line of sight then weights sigma_z by cos^2 i. Very little comes from
  where the fields sit in azimuth. MU3 rotates the fields 90 degrees and Delta_J moves by only +0.009.
- **The q 0.30 bracket (i 39, Read's HI inclination).** It gives -0.240 / -0.277 with D+2s +0.072 / +0.035. That is out
  of LOW, but the word is NO VERDICT, because the shape is rejected (p 8e-9).
- **Corners.** With every bracket that raises Delta_J applied together, Delta_J is -0.080 (D+2s +0.22).
- **The q / beta_z scan (explore only, not graded).** The level reaches about 0 only for a razor-thin layer (q <= 0.2,
  i ~ 37). There the predicted profile rises 7 -> 14 km/s, and the shape is rejected at p < 1e-12.
- **Shape (falling V_rms).** The falling profile is not reproduced. Form B's disc model predicts 14.4 / 16.6 / 17.7 km/s,
  RISING, against an observed 12.1 / 10.4 / 9.0 (p 1e-6). No q / beta_z in the scan gives a falling profile with an
  acceptable level. The only acceptable shapes (q 0.78, beta_z +0.5, p 0.13) sit at -0.73 dex.
- **Rotation.** At kappa = 1 the model gives mean |V| of 0.2 / 2.4 / 6.8 km/s against the observed 0.4 / 5.3 / 3.6, so
  the stars are a hot body. Rotation does not hide the missing second moment.
- **Kirby minor-axis sample (reported, not graded; 139 members, 3 bins, V_rms 11.4 / 9.1 / 11.0).** B gives -0.465 /
  -0.502 (D+2s -0.29 / -0.33), STILL FAILS LOW, with an acceptable shape (p 0.19). Newton gives +0.26. So the second
  azimuth agrees with MUSE: under the disc model both axes stay low.

## Controls (same disc treatment)

| object | B canonical / alt Delta_J | word can / alt | shift vs LGJ1 A3 spherical |
|---|---|---|---|
| NGC 185 (14 major-axis bins) | -0.015 / -0.049 | PASSES, FRAGILE (Model B gives NO VERDICT) | -0.166 |
| Fornax (8 bins, stars at their own positions) | -0.013 / -0.053 | NO VERDICT (disc shape rejected, p 7e-9), FRAGILE (beta_z +0.5) | -0.061 |
| NGC 6822 (Kirby, 4 bins; dIrr control in place of WLM) | +0.114 / +0.077 | PASSES, FRAGILE / PASSES | (no LGJ1 value) |

Newton: NGC 185 +0.455, Fornax +1.044, NGC 6822 +0.869, all FAILS HIGH. MOND tracks form B within 0.05 dex.

**One-sidedness.** The disc treatment does not lift everything. It raises IC 1613 by +0.16 but lowers NGC 185 by 0.17
and Fornax by 0.06: rotation-supported major-axis data gain the v_phi^2 term. No control moves into FAILS HIGH.
WLM was not used: Leaman 2012's per-star velocities are not public.

## Known answers and mutations

- **Known answers.** KA1 6.6e-6; KA2 5e-13; KA3 2.1 %; KA4 0.21 %; KA5 within 0.35 of its limit; rings 1.5 %; KA6 (A2)
  1.1 % / 2.0 %.
- **MU1 (V_rms x 1.5): BITES.** Delta_J moves by +0.352 exactly, and every control flips to FAILS HIGH.
- **MU2 (Newton in B's slot): BITES.** Every word changes.
- **MU3 (fields rotated 90 degrees): DOES NOT BITE as frozen.** The change is 0.009, below the 0.02 limit. The azimuthal
  placement matters little at q 0.45; the face-on control changes by 0.000.

## Hand estimate

- Lift of at most 0.15, to about -0.40, not FRAGILE: **partial miss.** The lift was +0.16 and the word is FRAGILE
  through q 0.30, though only to NO VERDICT.
- Model B at about -0.3 to -0.4: about right (-0.43).
- Falling shape not reproduced: **HIT.**
- Controls move by less than 0.1 and keep their words: **MISS.** NGC 185 moved by -0.17, and Fornax went to NO VERDICT on
  shape.

## Row 36

The disc geometry is a real but partial effect (+0.16 dex). It does not rescue IC 1613. On both footings IC 1613 STILL
FAILS LOW, FRAGILE. The fragility comes only from the thinnest bracket (q 0.30 / i 39), which reaches NO VERDICT and not
PASSES, because the disc model predicts a rising V_rms where the data fall. Model B and the minor-axis sample both stay
LOW without any fragility.

## Limits

- The law is algebraic on the vector field; there is no QUMOND curl term.
- The gas sits in the stellar plane, concentric with the stars; the centre bracket covers the 1.5' offset.
- There is no separate thick-disc / halo two-component tracer.
- Fields are evaluated at their centres.
- NGC 6822's HI disc is misaligned with its spheroid, and its gas scale is assumed (bracketed 1-3 R_d).
- beta_z is constant.
