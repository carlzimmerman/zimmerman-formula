# SHK4 AMENDMENTS (FROZEN_CRITERIA.md is never edited; sha256 in FROZEN_SHA256.txt)

## A0 (process note, 2026-11-23 ~01:40Z; before any graded number; no effect on results)

A progress line (stderr: step, t/t0, dt, zone and shell counts, running clip fraction) is printed every 100,000 steps.
It reads state only. The canonical 10.45 MAIN run was first started as a timing probe without it, killed after ~60 s
(output discarded), and re-run with it; that re-run is the graded run (log `run_probe_main_c1045.txt`).

## A1 (2026-11-23 ~01:46Z; POST HOC: written after the progress lines showed running clip fractions 0.10-0.47 and
dt ~ 5e-6, i.e. after numbers; diagnostic only, no word changes)

Seen in the progress lines: the first held shells sink to the centre (r ~ 0.3-1) and the running clip fraction is
0.10-0.47, far above the frozen 1 % line; dt ~ 4-6e-6 means no MAIN run can reach t0 inside the 4,000,000-step cap.
So the frozen words will be NOT EVALUABLE. To verify that fail as hard as a win (reported, never graded):
`shk4_diag.py` reads every saved run and compares, per held shell, its own jump in s (m/r^2) with the continuum
equilibrium gap 1 - s_eq = 1/(1 + g) (held balance s/(1 - s) = g, g = (M_b + all charge below)/r^2). If the jump is
much larger than the gap, one half-shell of a switched zone cannot sit at its own equilibrium without passing the
solvability edge: the clip is then the discreteness of the held charge (shell mass 1/(2 N_z) of the supply) against a
held core that the law itself places very near s = 1 inside a dense hot halo. The N_z 200 runs (heavier shells) give
the direction of the resolution trend.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.

## A2 (2026-11-23 ~02:00Z; POST HOC, process; no word changes)

- Grader fix after an interim grade: `word()` returned LANDS ON THE LAW for an empty cell list (a footing's 9.4 runs
  not yet finished). It now returns NOT EVALUABLE for a missing cell. The final grade ran after every run finished,
  so no graded word depended on the bug.
- `shk4_diag.py` (A1) extended to print the three innermost held shells (r, s_a) and the count of shells inside their
  own edge sqrt(m), after the first diagnostic numbers were read.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
