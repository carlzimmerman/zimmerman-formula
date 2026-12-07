BEO1 WORDS: A IDENTITIES HOLD (Python, 40 digits; mutation bites), Lean exit 0 and mutate exit 1 after the Mathlib restore (see the update below) / B PARTLY KNOWN (provisional) / C1 NO WORD (mutation M1 fails: shuffled g_N also reads PINNED AT ONE), both footings / C2 NO POWER, both footings / C3 NO POWER (K3 fails), both footings.

# BEO1 RESULT: reading the law's boost as an occupation number of field modes, and the fugacity family

Criteria: FROZEN_CRITERIA.md, commit aee0866573 (committed alone, before any part C number). No departures.
L-family (PRIMARY) is built on the record's law nu_L = 1/2 + sqrt(1/4 + 1/y). E-family (SECONDARY) is the brief's
exponential nu_E = 1/(1 - e^{-sqrt y}), which is not the record's law (RECORD_CHECK.md). nu_z = 1 + z/(t - z) with
t = e^x. z = 1 is the base law, z = 0 is Newton.

## Before the numbers: what the record check found

- The graders (QX8, LCT1, UDP1, CDT1) and RTS1's g^2/(a0 + g) = g_N all use nu_L, not nu_E. The brief's I1 to I8
  describe nu_E, which is McGaugh's function (STANDING.md section 8: "never use McGaugh's nu").
- Every nu > 1 can be written as 1 + n(x) with x = ln(nu/(nu - 1)). The occupation form alone carries no content; only
  what x is carries content. For nu_E, x = sqrt y. For the record's law, x = 2 arsinh(sqrt(y)/2) exactly (I0), which is
  sqrt y at low y and ln y at high y. So nu_L - 1 tends to 1/y, a power law, not exp(-sqrt y) (I7 holds only for nu_E).

## Part A: identities

| item | result |
|---|---|
| I0 nu_L = 1 + n(2 arsinh(sqrt(y)/2)) | max rel dev 7.8e-40, PASS |
| I1 / I2 / I3 (nu_E: occupation, coth, geometric sum) | <= 7.2e-40, PASS; sympy differences 0 |
| I4 phantom mass M n(r_M/r); I5 density M r_M n(n+1)/(4 pi r^4); I6 potential, dPhi/dr = g | <= 2.7e-40, PASS |
| I7 lim y^k (nu_E - 1) = 0, k = 1..6; I8 series 1/x + 1/2 + x/12 - x^3/720 | PASS (exact) |
| saturation nu_z <= 1/(1 - z) | PASS on the grid |
| contrast: lim y (nu_L - 1) = 1 | power-law tail for the record's law |
| mutation twins (n(n-1); sqrt -> identity; arsinh(sqrt y)) | all FAIL (0.75, 0.99, 0.079): MUTATION BITES |

Lean: BEO1.lean (I1_rational, I1_exp, I2_rational, I3_geometric, saturation, I0_core, I0_law) is NOT CERTIFIED. In the
first compile, four of the seven theorems raised no error and three errors were fixed in the file (two lemma names, one
redundant tactic). On the second compile, the system git refused every command until the Xcode licence is accepted
(exit 69). lake read that as a changed Mathlib URL, deleted `fable_independent_2026/lean_2026/.lake/packages/mathlib`,
and failed to clone it again. compile.txt exit=1. BEO1_MUTATE.lean was not compiled (compile_MUTATE.txt). The shared
Mathlib package needs restoring before any lane can compile Lean; that needs an owner action (accept the Xcode licence),
then a Mathlib clone at the manifest revision and `lake exe cache get`.

**Update, 2026-12-07, by the coordinating session (after the result commit).** The Mathlib package was restored at the
manifest revision 85e3a25e00 with a working git first on the PATH (`lake exe cache get`; the compiled files came from
the local cache, none were downloaded). Two proof endings were then fixed in `BEO1.lean`: `I0_core` needed a closing
`nlinarith [hd]` after `field_simp`, and the last `ring` of `I0_law` had no goal left. **BEO1.lean now compiles: exit 0,
seven theorems, no `sorry`. BEO1_MUTATE.lean: exit 1** (`compile.txt`, `compile_MUTATE.txt`, run 3 appended). So I1, I2,
I3, the saturation bound and I0 are certified in Lean; I4 to I8 stay Python-only. No word of parts B or C changes. Any
`lake` run must have a working git first on the PATH until the licence is accepted, or the package is deleted again.

## Part B: prior art (PRIOR_ART.md, provisional)

PARTLY KNOWN. The function is McGaugh-Lelli-Schombert's RAR fit (arXiv:1609.05917). Tuveri and Cadoni (arXiv:1904.08209)
derive the RAR from bosonic excitations of the dark-energy medium in thermal Bose-Einstein equilibrium with de Sitter
space, at zero chemical potential. An aggregator-listed preprint (attribution unverified, no arXiv id found) reportedly
writes nu = 1 + n_BE(sqrt x). This search did not find a fugacity extension or the record law's arsinh form.

## C1: SPARC discs (175 galaxies, 3389 points, Upsilon 0.50 / 0.70)

K0 (L-family) PASS: per-galaxy z = 1 residuals equal LCT1's A0 to 9.4e-16. Pooled rms equals LCT1's glaw rms to 1e-16.

| family, footing | rms(1) | rms(0.95) | rms(0.9) | z_best | reading | lowest allowed z | FIT z_best (not graded) | K1 / K2 | M1 (shuffled g_N) |
|---|---|---|---|---|---|---|---|---|---|
| L canonical | 0.11243 | 0.13013 | 0.15293 | 1 | PINNED AT ONE | 1 | 0.998 / 0.995 (tie) | 1.00 / 1.00 PASS | PINNED AT ONE: FAIL |
| L alt | 0.10288 | 0.11564 | 0.13780 | 1 | PINNED AT ONE | 0.98 | 0.98 | 1.00 / 1.00 PASS | PINNED AT ONE: FAIL |
| E canonical (secondary) | 0.11560 | 0.13332 | 0.15589 | 1 | PINNED AT ONE | 1 | 0.995 | 1.00 / 1.00 PASS | FAIL |
| E alt (secondary) | 0.10465 | 0.11783 | 0.14000 | 1 | PINNED AT ONE | 0.98 | 0.98 | 1.00 / 1.00 PASS | FAIL |

**C1 word: NO WORD on both footings** (the frozen rule: if M1 reads PINNED AT ONE, the grader is broken). With g_N
shuffled the rms is 0.67 to 0.68 dex and still rises steadily as z falls. The reason: lowering z can only lower the
prediction, and in the sample g_obs sits at or above the law. So "pinned at one" is set by the sign of the bulk residual,
not by the disc shape. K1 and K2 pass, so the grader can see a planted z = 0.95. It cannot tell a pinned law from a
sample with no structure at all. The FIT column (one Upsilon per galaxy, not graded) has its minimum at z = 0.98 on alt,
with an rms 0.0017 dex below z = 1, and at 0.995 to 0.998 on canonical. Upsilon freedom absorbs most of a small z < 1.

## C2: one fugacity for the low family (known answers PASS)

Known answers: per row, z = 1 / z = 0 equal UDP1's D_B / D_N to <= 5.0e-5 (the table's 4-decimal rounding). Class
medians equal CDT1's LAW / N to 1e-15. U320 inner equals CDT1's to 1e-16. FRIDA rows dropped (the sealed folder was not
opened). CFG936 tidal dwarfs left out (no per-row table).

| class (L-family) | n | z_C canonical [95 %] | z_C alt [95 %] |
|---|---|---|---|
| HUD (HIW1 central) | 105 | 0.416 [0.327, 0.594] | 0.411 [0.324, 0.588] |
| six LOW dispersion rows | 6 | 0.251 [0.000, 0.896] (23 % of resamples below Newton) | 0.247 [0.000, 0.892] |
| AGC 114905 (information) | 1 | 0.417 | 0.412 |
| U320 inner (information) | 1 | 0.090 | 0.088 |
| SPARC control | 153 | 0.997 [0.990, 1.000] control PASS | 0.976 [0.960, 0.988] control PASS (lower edge >= 0.95) |
| MW satellites | 42 | ABOVE THE FAMILY | ABOVE THE FAMILY |
| M31 satellites | 33 | ABOVE THE FAMILY [0.993, 1] | ABOVE THE FAMILY [0.989, 1] |
| cluster UDGs (stars) | 23 | ABOVE THE FAMILY [0.996, 1] | ABOVE THE FAMILY [0.985, 1] |

**C2 word: NO POWER on both footings.** The six-row interval is 0.89 to 0.90 wide, above the 0.8 line. Without that
rule, the HUD and six-row intervals overlap at about 0.33 to 0.59, below 0.9. So the data allow one z near 0.4 for the
low family, but six rows cannot test it. The E-family gives the same numbers to about 0.005 at these low accelerations
(NO POWER). **Limit of the idea:** MW satellites, M31 satellites and cluster UDGs sit above the law. A fugacity family
can only go down from the law, so it cannot describe them. One z below 1 for the faint field class would also move the
SPARC discs, which sit at z = 1 (canonical) or 0.98 (alt) by medians. So z would have to depend on the class, which makes
it a per-class fitted number, not a constant.

## C3: shape inside the HUD class (105 rows)

| footing | rms a Newton-parallel | rms b law-parallel | rms c saturating (z) | sd(a-b) / sd(c-a) / sd(c-b) | slope b | reading | K3 (Newton truth) | K4 (law truth) |
|---|---|---|---|---|---|---|---|---|
| canonical | 0.3301 | 0.3363 | 0.3286 (0.460) | 0.0119 / 0.0015 / 0.0106 | +0.38 +/- 0.23 | NOT SEPARATED | 0.055 FAIL, mock mean slope +0.42 | 0.785 PASS, mock mean slope +1.12 |
| alt | 0.3301 | 0.3365 | 0.3287 (0.453) | 0.0120 / 0.0013 / 0.0108 | +0.38 +/- 0.23 | NOT SEPARATED | 0.055 FAIL, +0.41 | 0.785 PASS, +1.12 |

**C3 word: NO POWER on both footings** (K3: a planted Newton-parallel truth reads NEWTON-PARALLEL or SATURATING in only
5.5 % of mocks). Measured bias: M_b and size errors of 0.10 / 0.08 dex move a slope-0 truth to a mock mean slope of
+0.42. Both readings at equal strength (information, no word): the real slope +0.38 +/- 0.23 sits on the biased Newton-
parallel mock mean (+0.42). It sits about 3 sd below the law-parallel mock mean (+1.12). The saturating fit (z about 0.46)
improves on Newton-parallel by 0.0015 dex, about 1 sd. Mutation (HUD g_obs permuted): reads LAW-PARALLEL with slope +3.5.
A g_obs with no tie to the row's g_N moves the axis, so the slope is not a clean shape gauge.

## What this lane does not show

- An identity is not a derivation. Any nu > 1 has an occupation form; the record's law has x = 2 arsinh(sqrt(y)/2), the
  literature's function has x = sqrt y. Neither x is derived from a field in a thermal state here.
- No part-C word exists: C1 NO WORD, C2 NO POWER, C3 NO POWER. Nothing here says the discs, the faint class or the HUD
  shape prefer or disfavour a fugacity below one.
- kappa = 1/2 stays FITTED. Nothing is adopted. The Lean certificate is missing (Mathlib deleted; restore needed).

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
