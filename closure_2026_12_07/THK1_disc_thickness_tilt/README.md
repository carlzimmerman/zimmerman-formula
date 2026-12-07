# THK1: thicker discs make the exact-field tilt worse, not better; G10b canonical HOLDS (FAILS), +0.220

Kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing. Criteria `THK1_CRITERIA.md`
(88a1970ec7, committed alone first). Opened on the owner's "Open both", testing the outside model's (Neon's) proposal
that realistic slow-disc thickness, not the field equation, is the lever on the canonical G10b fail.

## Plainly
- Graded row P3 (gas layers 0.40 kpc for every galaxy instead of 0.15; stellar z_d >= 0.30 R_d for Vflat < 100):
  canonical tilt +0.220 (QX8 +0.170), alt +0.110 (QX8 +0.090). G10b FAILS canonical, PASSES alt: both HOLD. G10a
  passes both (0.0557 @ U 0.58; 0.0556 @ 0.52). No tilt is resolved (sd 0.10-0.12).
- The whole shift comes from the gas: gas 0.40 alone gives +0.240; thicker slow stellar discs alone give +0.170, no change.
- My guess (tilt falls by 0.01-0.03) was wrong in sign.

## Why it goes the other way from Neon's idealised discs
QX8's model does not hold the gas mass fixed: it fits the gas annuli so that their in-plane Newtonian curve equals the
catalogue V_gas, at whatever thickness is assumed (post-result check `thk1_gascheck.out`: reconstruction rms 0.000-0.05
at both thicknesses on 12 slow galaxies, so it is not a numerical failure). A thicker layer that gives the same in-plane
Newtonian field carries more mass farther from the plane, and the exact AQUAL field in the plane falls further below the
algebraic law for it. Neon's discs held the mass fixed and let the Newtonian curve change. For SPARC, where V_gas is the
datum, the first is the relevant comparison. (SPARC's own V_gas assumes a thin layer; that convention is not revisited.)

Gas dominates the slow bin, so the deficit grows there, slow-galaxy Upsilon rises (median 0.71 -> 0.76) and the tilt grows.

## Where this leaves G10b canonical
Four lanes now agree that the fail belongs to the exact field equation acting on flattened, gas-rich discs, and none
moves it under the line: SPD1 (distances), QMD1 (QUMOND), THK1 (thickness: worse). The algebraic law passes everywhere.
The statistic is not resolved (sd ~0.12 against a 0.02-0.07 overshoot).

## Controls
KT1 own solve path at QX8's thickness reproduces QX8's parts exactly (both footings). KT2 ladder on P3, 12 galaxies,
0.0030 (line 0.005). KT3 grader reproduces QX11 / QX8 exactly. Mutation (g_obs x 1.5 at Vflat < 100): +0.66 / +0.69,
bites. Lean: THK1.lean exit 0; THK1_MUTATE.lean (thick lowers the tilt) exit 1.

## Not covered
No flaring, no hydrostatic gas model, no radially varying thickness; QUMOND not re-run; footing-consistent distances not
re-run.

Files: thk1.py, thk1.out/.json, thk1_MUTATE.out/.json, thk1_gascheck.py/.out (post-result, information), run_solve.txt,
parts/, Lean files and outputs.
