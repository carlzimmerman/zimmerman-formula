PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA9 RESULT: the simplest kinetic-polarization forms are KILLED on both footings; Part 1 is NOT EVALUABLE (control)

Criteria `FROZEN_CRITERIA.md` (0df40ad278, committed alone first). Departure D1 (`DEPARTURES.md`, 025cfd4e5a, post
result, committed alone before use; Part 1 controls only). Run `python3 -I -B pa9.py` (about 10 s; f05110d3f7); numbers
in `pa9.out`, `pa9.json`. Record data only, no fetch. A pass here would not be an adoption.

v* = 669 km/s is **the pasted text's number**: targeted looks in the record (FMC1, FMC2, FCL1, RTS1, NIS1, QX20, CDT1,
README.md, STANDING.md) did not find it.

NOT BLIND to the class misses, to SVO1 or to CDT1's matched result; that U cannot move toward zero for s >= 0 was known
analytically before any number. Assumed and not tested: the medium at rest and steady, sigma_m^2 = V_c^2 / 2 from the
system's own well, the medium's own density zero inside bound systems. The Solar System and wide binaries are not graded.

## Words

| | canonical | alt |
|---|---|---|
| **Part 2, S1** (a0 -> a0 (1 + s)) | **KILLED (U, E, C)** | **KILLED (U, E, C)** |
| **Part 2, S2** (law excess x (1 + s)) | **KILLED (U, E, C)** | **KILLED (U, E)** |
| **Part 1, as frozen** | **NOT EVALUABLE (control)**: one planted-H draw reads DIFFERENT on D-E | **NOT EVALUABLE (control)**: the same |
| Part 1 under D1 (post result, beside) | NOT EVALUABLE (control): planted H reads DIFFERENT in 24.5 % (D-U) and 14.5 % (D-E) of 200 draws | the same |

## Part 2: per-class table at v* = 669 km/s (class weighted means in dex; D = T2.SPARC rms / U_median)

Gates: D rms <= 0.0660 and 0.50 <= U_median <= 0.80; U, E, C |mean| <= 0.15. No system lacks a fixed point.

| footing | form | D (gate) | U (106) | E (7) | C (7 X-COP, law-only) |
|---|---|---|---|---|---|
| canonical | law (s = 0) | 0.056047 / 0.58 PASS | -0.611 FAIL | +0.210 FAIL | +0.467 FAIL |
| canonical | S1 | 0.055558 / 0.57 PASS | -0.612 FAIL | +0.200 FAIL | +0.347 FAIL |
| canonical | S2 | 0.055484 / 0.57 PASS | -0.613 FAIL | +0.195 FAIL | +0.177 FAIL |
| alt | law (s = 0) | 0.055826 / 0.52 PASS | -0.649 FAIL | +0.189 FAIL | +0.435 FAIL |
| alt | S1 | 0.055893 / 0.51 PASS | -0.650 FAIL | +0.178 FAIL | +0.302 FAIL |
| alt | S2 | 0.056324 / 0.50 PASS (U_median on the edge) | -0.651 FAIL | +0.172 FAIL | +0.089 pass |

s spanned at v* = 669 km/s (min, median, max): D (at Upsilon 0.50) 0.001, 0.011, 0.09-0.10; U 0.002, 0.005, 0.010;
E 0.04, 0.12, 0.14; C S1 0.78-1.36, S2 1.05-2.64. The boost is negligible in discs and UDGs, small in ellipticals
(E moves 0.010-0.017 dex), large only in clusters (C moves 0.12-0.35 dex). Per-system E and C rows are in `pa9.out`.

**Reading the misses, at equal strength.**
- U (-0.61 / -0.65): law reading: any s >= 0 raises the prediction, so neither form can lower it; the candidate's sign
  is wrong for this class. Data reading: the speeds are W50 / (2 x 0.866) with one assumed tilt and HIW1's central
  correction; an inclination or width systematic of this size would move the class, not the form.
- E (+0.20 / +0.18): law reading: at 2-8 Re the systems sit near g_N ~ a0 with s ~ 0.12, where both forms change the
  prediction by about 0.01-0.02 dex; the candidate does not reach this class. Data reading: Kroupa stellar masses, gas
  neglected; a heavier IMF or the hot gas mass would raise g_N and shrink the miss (7 systems, galaxy-to-galaxy SD 0.20).
- C (law-only, no cold share): S2 brings X-COP to +0.177 canonical / +0.089 alt; S1 to +0.347 / +0.302. Law reading:
  only S2 at alt reaches the line. Data reading: hydrostatic masses (a hydrostatic bias would raise M_obs and the miss),
  missing warm baryons (would lower it); 7 systems, class SD about 0.04 at s = 0, so the 0.05 floor is the per-system error.
- D: both forms keep T2.SPARC (s is at most about 0.1 in discs); alt S2's U_median sits on the 0.50 edge.

## Part 1: matched pairs (law residuals, s = 0; both X2 = log g_N/a0 and X3 = log R_c within 0.2 dex)

| footing | pair | n | means | difference | read |
|---|---|---|---|---|---|
| canonical | D-U | 73 / 92 | +0.019 vs -0.600 | +0.619 +- 0.040 | DIFFERENT |
| canonical | D-E | 8 / 6 | -0.017 vs +0.209 | -0.226 +- 0.099 | DIFFERENT |
| alt | D-U | 73 / 92 | -0.018 vs -0.637 | +0.620 +- 0.040 | DIFFERENT |
| alt | D-E | 8 / 6 | -0.044 vs +0.188 | -0.232 +- 0.098 | DIFFERENT |

D-C, U-E, U-C, E-C: NO OVERLAP (0 / 0) on both footings; clusters sit at 100-1500 kpc, beyond every galaxy.

Controls: label shuffle behaves (DIFFERENT in 0 % of shuffles for D-U, 4.5 % / 5.0 % for D-E). The single-draw planted
H (0.36 X2 + noise) reads DIFFERENT on D-E (-0.283 / -0.282) and the +0.30 offset then cancels on D-E (+0.017 / +0.018):
both misbehave, so the frozen word is NOT EVALUABLE. Under D1 (200 draws) the planted H's mean difference is +0.076 +-
0.036 (D-U) and -0.121 +- 0.092 (D-E), DIFFERENT in 24.5 % / 14.5 % of draws, above the 5 % line; the offset reads
DIFFERENT in 100 % (D-U) and 34 % (D-E). The 0.2 dex window is too coarse against a steep single-valued H.

Information only, not a word: the real D-U difference (+0.62) is about eight times the planted H's mean (+0.08) and 15
of the planted H's draw-to-draw SDs away from it; the real D-E difference (-0.23) is about one planted-H SD from that
control's mean (-0.12), so D-E carries no weight even informally.

## Controls for Part 2

- s = 0 reproduces the law exactly: D 0.056047 / 0.055826 (PA7 KA1); U -0.611165 / -0.649057 and E +0.209888 /
  +0.188763 equal the weighted means of SVO1's r column; C point mean +0.467499 / +0.434523 equals QX20's KA X. All OK.
- v* x 3 moves the hot classes in every form (E +0.009 to +0.015, C +0.107 to +0.318): behaves.

## NOT EVALUABLE, and why

- Part 1, both footings: the planted single-valued H control misbehaves (frozen single draw, and as a 200-draw rate
  under D1).
- Groups (QX20's G rows) are not graded: they need an assumed stellar-to-gas fraction (QX20's f* = 0.5).
- C uses only the 7 X-COP systems with stellar profiles on disk (A1795, A2029, A2142, A2319, A644, A85, ZW1215).

## POST HOC information (not a word)

v* fitted on a seeded half of the 14 hot systems (E and C pooled) and scored on the other half: S1 301 / 335 km/s
(canonical / alt), other half +0.024 / +0.023 (law +0.445 / +0.412); S2 585 / 633 km/s, other half +0.063 / +0.060.
The pooled mean hides the split: no v* moves E (s stays small at 2-8 Re), so the fit lowers C past zero to cancel E's
+0.2. At those v*, U stays at -0.61 to -0.65 and D reads 0.0550-0.0570 (alt S1 U_median 0.49, outside the window).

## Unlike-baryons condition (owner 2026-12-06)

Checked by reading the candidate's specification, not by a measurement: the dark medium here couples only
gravitationally (through chi in the field equation), carries no electromagnetic or strong charge, is not standard-model
baryons and has no mirror-sector content. The condition is met as specified. Its density inside bound systems is set
to zero in this lane, so its own mass plays no part in any graded number.

## Lean

`PA9.lean` checks every word above from the printed numbers (arithmetic only, no sorry, no axiom): exit 0
(`compile.txt`). `PA9_MUTATE.lean` moves alt S2's E mean 0.1723 -> 0.1423 and fails as it must: exit 1
(`compile_MUTATE.txt`). Run: `cd fable_independent_2026/lean_2026 && lake env lean
../../particle_path_a/PA9_kinetic_polarization_kill_test/PA9.lean`.

## Verified / inferred

Verified: every number above (one run, fixed seeds). Inferred, not checked: that sigma_m^2 = V_c^2 / 2 is the right
reading of the candidate's s (an anisotropic or non-isothermal medium would change s by order unity, which cannot
rescue U's sign); that the toy instability argument of the pasted text does not change the static phenomenology.

## D2 (POST RESULT, 2026-12-07): the record's own crossing speed on each footing

Written by the coordinating session; departure committed alone before the run (DEPARTURES.md D2). **The statements above
that 669 km/s is not found in the record are superseded:** the record holds this scale as the joint's crossing speed,
v*(0) = 668.53 km/s (canonical) / 807.93 km/s (alt) (JNT2; DSC1 RESULT.md KA-B). The frozen run used 669 km/s on both
footings, so its alt rows used the canonical speed. `python3 -I -B pa9_d2.py` (25 s) runs pa9.py unchanged except for
v*, one footing per run, and writes only `pa9_d2_*` files. The frozen words above stand as the frozen words.

| footing, v*(0) | form | D rms / U_median (gate) | U mean | E mean | C mean | word under D2 |
|---|---|---|---|---|---|---|
| canonical, 668.53 km/s | S1 | 0.055558 / 0.57 (P) | -0.6122 | +0.1997 | +0.3467 | KILLED (U, E, C) |
| canonical, 668.53 km/s | S2 | 0.055484 / 0.57 (P) | -0.6131 | +0.1954 | +0.1764 | KILLED (U, E, C) |
| alt, 807.93 km/s | S1 | 0.055852 / 0.51 (P) | -0.6499 | +0.1810 | +0.3420 | KILLED (U, E, C) |
| alt, 807.93 km/s | S2 | 0.056098 / 0.51 (P) | -0.6506 | +0.1775 | +0.2321 | KILLED (U, E, C) |

- Canonical: unchanged to the third decimal (669 against 668.53 km/s).
- Alt: s is smaller by (669 / 807.93)^2 = 0.686, the hot classes move less, and S2's cluster mean is +0.2321, outside
  the 0.15 class line. The frozen alt S2 word KILLED (U, E), with clusters at +0.0894, came from running alt at the
  canonical speed. Under D2 no form on either footing brings any hot class inside its line.
- The direction (alt E and C closer to the law's +0.189 / +0.435) was stated in D2 before the run and is what the run
  shows. The s = 0 and v* x 3 controls behave in both runs. Part 1 does not use v* and is unchanged.
- Lean: `PA9_D2.lean` (exit 0, no sorry, no axiom; `compile_D2.txt`) checks the four words under D2 and the two speed
  ratios from the printed numbers; `PA9_D2_MUTATE.lean` moves alt S2's C from 0.2321 to 0.1321 and fails as it must
  (exit 1; `compile_D2_MUTATE.txt`).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
