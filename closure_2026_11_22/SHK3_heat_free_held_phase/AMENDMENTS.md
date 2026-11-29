# SHK3 AMENDMENTS (FROZEN_CRITERIA.md is never edited; sha256 in FROZEN_SHA256.txt)

## A1 (2026-11-23 ~01:23Z; POST HOC: written after the graded numbers were read AND after both diagnostics below had
already been run (disclosed: this note was written afterwards, not before); diagnostics only, no word changes)

Read in the graded runs: every MAIN run (S1 and S2, N_z 200 and 400, log M_b 9.4, 10.45, 11.5, both footings) stops
with "zone inverted" at t/t0 0.012-0.050, after 2-9 switches, with clip fractions 0.11-0.47. So the frozen lane word is
NOT EVALUABLE on both footings. To verify that fail as hard as a win (reported, never graded):
1. `shk3_diag.py`: from each saved state (the last good state before the inversion) list the held zones, their widths,
   s = S/r^2 at their nodes, and on the outermost held node the inward acceleration from the hot envelope's pressure,
   the push and gravity. Outputs shk3_diag_<runs>_main_N<NZ>.out/.json.
2. `run_A1_dtfac.sh`: MAIN on the four S1 cells with every dt limit 5x smaller (DTFAC 0.05 instead of 0.25), outputs in
   runs_A1_dtfac005/. If the inversion were a time-step artifact it would move or vanish.
Nothing else is changed. Adopts nothing. kappa = 1/2 FITTED; not theory closed.
