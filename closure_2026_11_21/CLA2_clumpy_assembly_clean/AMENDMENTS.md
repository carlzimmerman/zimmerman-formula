# CLA2 amendments

## A1 (before any graded number; 2026-11-22 UTC, after the first pilot) -- a draw with no turnaround region

- The first pilot (log M_b 9.4, draw 0, N_g 24) formed no region about the tracked centre whose mean enclosed density
  reaches rho_ta(z 0) (largest ratio 0.84 about the centre; the random field had delta_TH(R_L) = -2.89 before the
  constraint, -1.9 sigma). The driver's mass function crashed on the empty set. It now returns "no mass" (NaN) for such
  a run, which fails the gate like any other miss; the draw is recorded in draws.json. No rule changes; the pilot was
  not re-run (its file is reused).

## A2 (before any graded number; 2026-11-22 UTC, after seven pilots at log M_b 9.4) -- linear pre-screen and centre start

- Seven 9.4 pilots (draws 0-6; draws.json moved to runs/superseded_A2/ with their files) gave: no turnaround region
  (draws 0, 5), a single particle or two (draws 2, 3, 4: the tracked centre sat in a void), 9.60 (draw 1), draw 6 not
  read. Cause, checked on the initial field: at 9.4 sigma_R = 1.56 exceeds delta_ta,lin = 1.32, so the one-radius
  constraint often leaves a central linear underdensity (draw 2: delta_TH(0.3 R_L) = -0.38) and no halo forms at the
  centre; and the shrinking sphere stopped at once when its first sphere held fewer than 200 particles, so the centre
  never left the origin (only 5,449 particles in a pilot).
- Changes (applied to every run from now on; all earlier pilots superseded, none used):
  1. Linear pre-screen of each draw (free, on the production grid): the constrained field's top-hat delta_TH(< f R_L)
     must be >= delta_ta,lin at f = 0.25, 0.35, 0.5, 0.7, 0.85 (the centre collapses inside-out, a peak) and < it at
     f = 1.15. Every draw's profile and pass/fail is recorded in draws.json. Draws are still taken in order; up to
     80 pre-screened draws and 16 pilots per mass. Pre-screen pass rates over draws 0-29 (looked at before restarting):
     9.4 14/30, 10.45 16/30, 9.0 16/30, 10.9 15/30.
  2. Centre: if the first shrinking sphere holds fewer than 200 particles it is enlarged x 1.5 (up to 4 x) first.
- Pilot gate, production gate, quotas, resolution, words: unchanged. Disclosed: this selects halos that are centred
  peaks of the target mass; the halo-to-halo scatter is measured within that ensemble.

## A3 (before any graded number; 2026-11-22 UTC, after three A2 pilots) -- rescale the constraint by the pilot's miss

- The first A2 pilots all landed high: 9.4 draw 1 at 9.60, 10.45 draw 0 at 10.73, 9.0 draw 0 at 9.33 (+0.2 to +0.3 dex;
  CLA1's well-formed halos did the same: 9.66, 10.79). The N-body turnaround mass of a constrained peak systematically
  exceeds the spherical estimate, so a fixed-radius constraint would almost never meet a 0.08 dex pilot gate. (A
  driver bug also re-used a variable name and stopped each mass after one pilot; fixed.)
- Change (the task's "redraw or rescale the constraint"): per draw, up to three pilots. Pilot 1 uses the constraint
  at R_L (lambda = 0). If it misses by Delta = log M_b(pilot) - target, the next pilot puts the same constraint value
  delta_ta,lin at the top-hat radius R_L 10^(lambda / 3) with lambda <- lambda - Delta (the same white noise, box,
  patch, grid and softening: only the constraint radius moves). A pilot with no halo at the centre (< 200 particles
  inside r_ta) ends the draw. The draw passes if its last pilot is within 0.08 dex; production uses that lambda.
  Every pilot of every draw (lambda, mass) is in draws.json. The production gate (0.10 dex, N >= 1000) is unchanged.
- The S controls (lambda = 0) already run for 9.4, 10.45 and 9.0 are kept; S is graded at its own mass (section 3).

## A4 (before any graded number; 2026-11-22 UTC) -- pilots dropped; the constraint is iterated at production resolution; sleep

- Under A3, 9.4 draw 1 piloted at 9.595 (lambda 0) then 9.421 (lambda -0.195, pass), but its production run
  (N_g 44, lambda -0.195) formed a 9.210 halo (fails the 0.10 dex gate). An N_g 24 pilot misses the N_g 44 mass by
  0.2 dex at the dwarf end, so it cannot gate. That production run's wall was 25,393 s because the Mac slept between
  steps 500 and 1000 (steps 1-500 took 121 s); the driver's wall-clock budget then stopped every later job. No D_k or
  f_k of any run has been computed.
- Changes: (1) no pilots. Each pre-screened draw is run at production resolution (N_g 44) with lambda = 0; if it misses
  the 0.10 dex / N >= 1000 gate by Delta, it is re-run with lambda <- lambda - Delta, at most three runs per draw; a run
  with no halo (< 200 particles inside r_ta) ends the draw. The first gate-passing run of a draw is that draw's graded
  run; the others are listed in draws.json (prod_iters) and in the output. 9.4 draw 1's run above is its first
  iteration (next lambda -0.005). Earlier pilots are kept in draws.json as superseded_pilots_A3 and used for nothing.
  (2) The driver runs under `caffeinate -i` (a process-level no-idle-sleep assertion while it runs; no setting is
  changed). (3) The remaining driver budget is 9,000 s of wall from this restart; jobs in the frozen priority order
  (9.4, its S, the 9.4 convergence pairs, 10.45, 9.0, 10.9, R) that do not fit are not started and are reported missing.
- Compute before this restart: about 1,300 s of GPU work (16 pilots of ~30-40 s, three S runs 153 / 203 / 344 s, one
  production run ~250 s of active stepping).

## A5 (before any graded number; 2026-11-22 UTC, 1,854 s into the A4 driver) -- no constraint iteration; two convergence seeds

- A4's rescaling barely moves the mass: 9.4 draw 5 went 9.682 -> 9.651 -> 9.617 for lambda 0 -> -0.282 -> -0.533,
  draw 6 9.625 -> 9.574 -> 9.520 for lambda 0 -> -0.225 -> -0.399 (a response of 0.1-0.25 dex per dex): the halo's
  excess mass comes from the field outside the constrained radius. Iteration spends three runs per failed draw.
  Draws 1 (second run, 9.499) and 7 (first run, 9.497) passed.
- Changes: one production run per draw from now on (lambda = 0; the gate is 0.10 dex as frozen); the 9.4 convergence
  pairs use the first two gate-passing seeds (the criteria's budget clause). Nothing else changes. 9.4 draw 1's
  lambda -0.005 run stays its graded run (first gate-passing run of the draw, A4 rule).
- The restarted driver's wall budget is 7,000 s (9,000 s of A4 less the 1,854 s spent and the stop).

## P1 (POST HOC, after cla2_grade.out; reported only, no word) -- every production run at its own mass

- The gate kept 4 of 16 runs at 9.4 and 3 of 16 at 10.45 (the A5 driver hit its budget before 9.0, 10.9 and R).
  Most runs formed halos 0.1-0.3 dex above target. All 32 production runs (first run of each draw; 9.4 draw 1's
  graded run) with N(<r_ta) >= 1000 are graded at their own mass in cla2_posthoc_P1.py -> .out / .json: per group a
  straight-line fit of log10 D_k against log M_b(run), D at the target mass from the fit, and the residual scatter.
  Reported only; the frozen words come from cla2_grade.out.
