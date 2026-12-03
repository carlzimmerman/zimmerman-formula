# FBR1 AMENDMENT A1: H2 (G8b) is computed after all — step 1 of its route, the finer W4c(b) ladder

Committed ALONE, before any script or number of this amendment.
- **Why:** the meter stayed at 91 % after section 1 landed, leaving room the criteria (section 3) had not expected.
- **What it does:** it replaces section 3's "H2 is NOT computed" with the step below.
- Nothing else in `FROZEN_CRITERIA.md` changes.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## What G8b needs (`formB_full_gates/TABLE.md` line 49)

"A finer W4c(b) ladder on the Solar-System background, then a non-radial well-posedness test of the Pi^6 blend." This
amendment does the first step only.
- The Solar-System background does not depend on the stiffness point: V3X's background has dust 0.
- STF2 / decision 2026-12-03d: at P9 "the action's own stiffness does nothing in galaxies or the Solar System".

## The run

- **Code.** V3X's `v3x_w4c_health.py` (`rebuild_2026_10_22/V3X_v3s_close_undecided/`), copied by a generator script,
  `make_fbr1_h2_ladder.py`, with exactly these substitutions and no others; the generator asserts each one matches
  once:
  1. The spectrum ladder `for nd in (8, 12, 16):` (its second occurrence) becomes `(16, 20, 24)`. The K3
     uniform-ball known answer keeps 8, 12, 16.
  2. The ladder pair `nd12` / `nd16` in the ladder metric becomes `nd20` / `nd24`, and its printed label "12 -> 16"
     becomes "20 -> 24".
  3. `sys.path.insert(0, HERE)` points to V3X's folder, for its solver module.
  4. The output names `v3x_w4c_health{TAG}` become `fbr1_h2_ladder{TAG}`.
- **Unchanged:** the background, brackets, l = 0-4, the boundary conditions, the precision ladder (30 / 60 digits), the
  outer-radius test, every other check, and V3X's own lines.
- **The ladder line:** the lowest three omega^2 change by < 5e-2 between the last two rungs (20 -> 24), for every l
  and both brackets, on both footings.
- **Estimate made before the run, from V3X's committed 8 / 12 / 16 values:** the successive-change ratios are 3.1-5.0,
  about third order, so the 20 -> 24 change should be about 2 % where 12 -> 16 was 14.6 %. This is an expectation, not
  a criterion.

## Words for step 1 (per footing)

- **FAILS:** an omega^2 <= 0, or a kinetic or gradient matrix not positive definite, at BOTH of the two finest rungs
  (a converged instability).
- **STEP 1 MET:** on both footings, every graded case has every omega^2 > 0, both matrices positive definite and
  V >= gamma_L; the ladder line holds; the precision ladder holds; K3 and K4 hold. G8b then stays **NOT DECIDED**, with
  one item left: the non-radial test of the Pi^6 blend.
- **Otherwise: STEP 1 NOT MET.** G8b stays NOT DECIDED as before.
- **The tensor-root line is reported, not graded here.** V3X found the relativistic tensor roots up to 1.2e-10 below
  omega^2 = k^2, which is subluminal. That is a speed (G4's subject), not a gradient instability.

## Twin

The generated script with `V3X_MUTATE=noscreen` (gamma_L -> 0), which bit in V3X (omega^2 < 0 in 10 cases), must again
read omega^2 < 0 on the finer ladder.

## Compute

One thread each, nice 17, at most two processes (the main run and the twin). The DR4CS1 chain keeps priority.
