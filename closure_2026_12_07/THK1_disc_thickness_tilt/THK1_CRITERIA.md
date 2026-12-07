# THK1: does realistic disc thickness move the exact-field G10b tilt? (criteria, frozen before any number)

Owner, 2026-12-07 UTC: "Open both", after the outside model (Neon) proposed that slow-disc thickness, not the field
equation, is the lever on the canonical G10b fail (AQUAL +0.170, QUMOND +0.180 vs |t| <= 0.15; algebraic law +0.020).
Kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing.

Not blind: QX8 / QX11 / SPD1 / QMD1 numbers known, including QX8's reported sensitivity on 12 galaxies at U 0.60
(z_d x 2: median |dT| 0.0018, max 0.0497; z_g x 2: median 0.0006, max 0.0228). No thick-disc grade has been computed.

## What QX8 assumes (unchanged elsewhere)
Stars: exp(-|z|/z_d)/(2 z_d), z_d = 0.196 R_d^0.633 kpc (z_d/R_d 0.25 at R_d 0.5 kpc, 0.11 at 5 kpc). Gas: sech^2
annuli with z_g = 0.15 kpc for every galaxy.

## The thick prescription (main row, P3), frozen
- P1 gas: z_g = 0.40 kpc for every galaxy (HI layers of nearby discs and dwarfs are a few hundred pc thick; a single
  sheet of 0.15 kpc is at the thin end).
- P2 stars: z_d = max(QX8's z_d, 0.30 R_d) for galaxies with 0 < Vflat < 100 km/s (low-mass discs are intrinsically
  thicker; Vflat is the selector because the record has no per-galaxy thickness; stated as a modelling choice, and it
  touches only the slow bin of the tilt), QX8's z_d otherwise.
- P3 = P1 + P2: the graded row, both footings.
P1 alone and P2 alone: information rows, canonical only.
Everything else as QX8 (grid 160x48, nodes, components, AQUAL solver read-only); new parts in this lane's parts/.

## Gates and words (QX8 / QX11 graders via SPD1's grade_set, unchanged)
G10a: rms <= 0.0660 and median U in [0.50, 0.80]. G10b: |t| <= 0.15, bootstrap 4000 seed 20261106.
Per footing on P3: G10b ON THICK DISCS PASSES / FAILS (HOLDS / FLIPS vs GTL1), RESOLVED if sd < 0.075;
G10a ON THICK DISCS PASSES / FAILS. Also printed: the tilt shift dt = t(P3) - t(QX8).

## Controls (before any word)
- KT1: this lane's solve path with QX8's own thicknesses reproduces QX8's parts on galaxies 0, 60, 120 (max |dT| <= 1e-6),
  both footings.
- KT2: ladder 240x72 vs 160x48 on P3 for QX8's 12-galaxy subset, canonical, max |dT| <= 0.005.
- KT3: the grader reproduces QX11's t and QX8's S on QX8's parts (|d| <= 1e-9).
A failed control -> GRADER FAILED for the words it guards.

## Mutation (thk1_MUTATE.*)
g_obs x 1.5 at 0 < Vflat < 100 on P3 must FAIL G10b on both footings.

## By-hand expectations
QX8's sensitivity says thickness moves T by ~0.002 dex at the median, so the tilt should move by about -0.01 to -0.03
(Neon's idealised discs suggest up to -0.03 to -0.07 in fitted Upsilon for pure-thick LSB discs). Guess: canonical t
about +0.15 to +0.16, G10b still FAILS by a hair, NOT RESOLVED. Low confidence.

## Lean
`decide` on the printed |t| and rms / U against their lines, and a MUTATE file that must fail.

## Not covered
No flaring, no radially varying thickness, no hydrostatic gas model; QUMOND not re-run (QMD1 showed it tracks AQUAL);
footing-consistent distances not re-run.

## RESULT (appended after the run; the text above is unchanged)
KT1-KT3 PASS (KT1 0; KT3 exact; KT2 ladder 0.0030). Mutation bites (+0.66 / +0.69). Canonical P3 tilt +0.220 (dt +0.050):
G10b ON THICK DISCS FAILS, NOT RESOLVED, HOLDS. Alt +0.110 (dt +0.020) PASSES, HOLDS. G10a passes both. Info: gas 0.40
alone +0.240; slow stars alone +0.170 (no change). By-hand expectation (dt -0.01 to -0.03) WRONG IN SIGN. See README.md.
