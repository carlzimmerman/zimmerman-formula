# SHK1 departures (append-only; each entry committed alone before it is used)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C1 (compute note, not a change of method), 2026-12-05

The coordinator's disk update replaces the brief's figures: free disk was 165 GB (decimal) at 15:18 UTC (the machine
is probably staging a system update; no lane caused it). This lane's floor is 157 GB free (not 170 GB) and the F/work/
cap is 1.5 GB (not 3 GB). Free disk is checked before each batch of runs; below 157 GB the lane pauses and reports.
Only the profiles and scalars the grader reads are written; no full-field snapshots beyond those the convergence check
needs. No line of FROZEN_CRITERIA.md changes.

## D1 (compute, m6 2-D grids), 2026-12-05, written before any graded 2-D run

Measured cost (2-D sphere known-answer run, form b0.8, dr 1e-3, N_theta 64: 71 s) puts the m6 2-D ladders as frozen
(domain to R2 = 2.83, t_end 0.330, signal speed 2.8) at about 55 min per (closure, deformation), 220 min for m6 alone,
beyond the lane's 5 h with the other rows and twins. Change, for the m6 row only: the 2-D radial ladder is
dr = 4e-3, 2e-3, 1e-3 at N_theta 64, the angular ladder N_theta = 32, 64, 128 at dr = 2e-3, and the eps = 0.05 run is at
(dr 2e-3, N_theta 64). Every line, tolerance and word of section 7 is unchanged; the m6 2-D words are read on these
grids and say so. The form rows keep the frozen grids. The 1-D ladder is unchanged for all rows.

## D2 (information runs, not graded), 2026-12-05, written after the graded 1-D outputs and before these runs

The frozen 1-D words are read on the frozen ladder only and are not changed by anything below. Two information
passes, run after every graded 2-D job (the 2-process cap), each labelled INFORMATION in RESULT.md:
- (a) A fifth 1-D rung, dr = 6.25e-5, for all six (row, closure), with run1d.py unchanged (outputs to
  `parts_1d_info.jsonl` and work/), to show whether the quantities that miss the frozen lines (the leading shock's
  Delta_v at BL3's T_half time, the Pi ratio of a shock next to the vacuum edge, b0.4's T_half_w) keep converging.
- (b) `info1d.py`: the third current made visible per closure at dr 2.5e-4. Under closure A, the jump the
  khronon phase acquires at the leading shock, d[theta]/dt = s [v] - [B] (B = v^2/2 + h, s from the shock track),
  integrated to t_end; under both closures the energy change normalised by the initial kinetic energy as well as by
  E(0). Shock states are read 8 cells either side of the detected leading shock at every output (5e-4).

## D3 (information twins, not graded), 2026-12-05, written after the frozen twins read blind and before these runs

As frozen, the twins do not bite: T-EOS (h - 0.5 Pi, elliptic only where f'' < 0.5, i.e. the thin layer q < 0.28 next
to the vacuum edge) reads BOUNDED, NOT CONVERGED, and T-GRID (central theta flux) carries no GRID MODE flag. So the
frozen 2-D word is NOT DECIDED (TWIN BLIND), and it stays so. To learn whether the 2-D measures can see an instability
at all (information only; nothing below changes a frozen word), two stronger plants on the same configuration
(form b0.8, closure A, l2, eps 0.1, both ladders), with the same lines:
- T-EOS2: h_twin = h_blend - 2 Pi (c^2 = Pi (f'' - 2) < 0 everywhere except the f'' spike near q = 0.52): elliptic
  in the bulk.
- T-GRID2: the theta flux of HLL with the sign of its dissipation term reversed (anti-diffusion at the grid scale),
  plus the 1e-6 checkerboard seed.
Code: shk_core.py gains EOS kind 'twin2' and theta_flux 'anti'; run2d.py gains variants tEOS2 / tGRID2. No other
code path changes (checked by rerunning nothing graded).

## D4 (information, not graded), 2026-12-05, written before the runs

At the frozen t_end the leading shock of the form rows sits 0.005-0.008 outside the vacuum edge (b0.8 A: shock
1.029, front 1.021), so the frozen window ends just as the shock reaches the switch. To see what happens when it
arrives (shock breakout into the soft side: bounded, or a vacuum catastrophe), `info_long.py` runs the 1-D spherical
problem to 2 t_end for every row and closure at dr 2.5e-4 and 1.25e-4, printing every 0.005: front radius, leading
shock radius and Delta_v, charged speed, number of vacuum/charged transitions, compression C, min Pi, finiteness.
The breakdown flags of section 5 are applied to it as information. Nothing here changes a frozen word.

## C2 (compute note, information runs only), 2026-12-05

At about 17:36 UTC free disk read 155 GB, under the 157 GB floor; the workers stopped themselves before their next
job and the coordinator was told. The lane's folder is 3.4 MB. Information runs resume only after two readings at or
above 157 GB a minute apart. The T-EOS2 plant (D3) drives charged speeds from 4 (dr 2e-3) to 14 (dr 1e-3), so its
time step collapses; its (dr 5e-4, N_theta 64) and (dr 1e-3, N_theta 128) runs are dropped for compute (the other
three are kept and reported as such). T-GRID2 keeps all five grids. No graded run or word is affected.

## C3 (compute note), 2026-12-05

Coordinator's message: the disk drop is swap from another lane (13.3 GB of swap in use against 3.4 GB at 15:18 UTC),
not this lane (folder 3.4 MB). Resume the information runs without waiting for 157 GB; the floor is now 152 GB free
(decimal) and the F/work/ cap 20 MB; check before each batch and stop only under 152 GB. If the information runs
would take more than about 40 min in all, the long 1-D run (D4) is dropped and said so here before RESULT.md.
Estimate at resumption: about 25 min (fifth rung for b0.4, info1d, the long run) beside about 20 min (D3 twins), two
processes, so all are kept. The workers' disk line is changed from 157 to 152 GB.

## C4 (compute note, information twins), 2026-12-05

T-GRID2 drives charged speeds from 25 (dr 2e-3) to 147 (dr 1e-3), so its time step collapses; its (dr 5e-4,
N_theta 64) run was stopped by hand after 3 min with no output, to keep the information runs near the coordinator's
40 min. Its radial ladder therefore has two rungs (reported as such); its angular ladder (N_theta 32, 64, 128 at
dr 1e-3) is run in full, wall time permitting, and any rung not finished by 18:35 UTC is stopped and reported missing.
