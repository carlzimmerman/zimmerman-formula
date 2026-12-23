# MBF7 nphi 16 check of the wide binary with the host stream: frozen lines (committed alone, before any script or number)

POST HOC. This check was decided after the circular lanes reported and after Carl's decision of 2026-12-22
(`../CARLS_DECISION_2026-12-22_MATCHED_CORE_INFORMATION.md`). It moves no word by itself.

Information only, for mu_K = 0. P9 is not evaluated. No gate word moves, and the hosted rows keep their static grading
(Carl's decision 2026-12-05c). kappa = 1/2, 5.41 and L* are FITTED. The footings are never pooled.

## Why

`../RESULT_CIRCULAR.md` section 3. In the single-stream reading with the host's charge streaming past, MBF7 loses the
wide binary's hold solve:
- canonical at 0.858 t_M, relative residual 3.88e-6, with f_EFE 0.570 / 0.483 / 0.642 at 5 / 10 / 20 kAU;
- alt at 0.900 t_M, 4.34e-6, with 0.582 / 0.498 / 0.646.

A retry with MBF5's Newton fails at the same moment on both footings. MBF7 could not tell whether the exact law has no
Xi there or the grid is too coarse (its RESULT section 4; DEPARTURES). Its nphi 16 reruns, the azimuthal half of that
question, were not run. This check runs them.

## Runs

- **Code:** MBF7's own `../MBF7_circular_numerics/mbf7_run.py` and `mbf7_core.py`, unchanged, as committed in
  3bfb031852. The sha256 sums are checked before each run:
  - mbf7_run.py c8d1071260532fe3e982248d2468250760285dd0e1e5a2030ac227ef83c037fb
  - mbf7_core.py a32d119d6c814271ad614e690cde0d2b46ec280dd11b57bea9096ebd2557cb0d
- Outputs go to this folder, not the lane's.
- **Arguments:** the stored arguments of MBF7's two production runs, `WB_<footing>_SS_..._stcirc_..._np8_rout2000_corepass`
  (one clock, pass-through core, stream circ at W = Omega R_GC, end 1.5 t_M), with two changes:
  - nphi 16 in place of 8;
  - the wall cap raised from 5,400 s to 21,600 s, so the run is not stopped by the budget. This is a budget, not physics.
  No retry. The hold-solve iteration limit stays at MBF7's 25.
- Both footings, one run each. Nothing else is run.

## Lines

- **N1 (graded).** Does the nphi 16 run pass MBF7's loss time (0.858 t_M canonical, 0.900 t_M alt) without losing the
  hold solve? Each footing is judged on its own.
- **N2 (graded, only where N1 is met and the run reaches 1.5 t_M).** The per-system word by MBF7's own rule
  (`mbf7_aggregate.py`, C5 of the circular addendum): STRIPPED if f_EFE < 0.5 at the graded radii.
- **Information only:**
  - the largest abs(f_EFE(nphi 16) - f_EFE(nphi 8)) at 5, 10 and 20 kAU over the times both runs printed;
  - where a run loses the hold solve: its time, its residual, and the largest monopole flux and the host's flux it
    reports, against nphi 8's;
  - f_EFE at the end, and against MBF8's single-stream stream-on result.

## What the outcomes mean (fixed now)

- **N1 met and the run reaches 1.5 t_M.** On that footing the nphi 8 loss was a limit of the azimuthal grid, not of the
  exact law. Its word is reported by N2. If both footings strip, MBF7's single-stream wide binary with the stream reads
  STRIPPED at nphi 16, and so agrees with MBF8 there. POST HOC: whether this settles the single-stream item of the
  circular word is Carl's call. Until he decides, the frozen word stays as reported.
- **The hold solve is lost at nphi 16 within 0.05 t_M of nphi 8's time.** No sign of an azimuthal grid limit. The
  reading that the exact law has no Xi there gains support. A radial grid limit is not tested here. The item stays open.
- **The hold solve is lost more than 0.05 t_M after nphi 8's time, with f_EFE still at or above 0.5 at a graded
  radius.** The grid matters, but the question is not settled. The item stays open.
- **The wall cap is reached before 1.5 t_M without a loss.** Reported as far as the run got. If it passed nphi 8's
  loss time, N1 is met, and N2 is NOT EVALUABLE.

No line is changed after a number is seen.
