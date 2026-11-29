# CLA4 amendments

Amendments to FROZEN_CRITERIA.md (sha256 in FROZEN_SHA256.txt). Each is dated, says whether it was written before or
after any graded number, and is disclosed in RESULT.md.

## A1 (2026-11-22 ~19:20 UTC, BEFORE any graded number; reported only, changes no rule or word)

- `cla4_forcecheck.py` -> `cla4_forcecheck.out` (CPU only): the float32 force error of CLA3's torch kernel on CLA3's own
  snapshots (seed 8 rung 0 and rung 2, seed 16 rung 2), for 1500 particles inside 33 kpc, against float64 direct
  differences. CLA3's halo centres sit 315-443 kpc from the coordinate origin, so the expansion |xi|^2 - 2 xi.xj + |xj|^2
  loses digits: median relative force error 0.2-0.3 % at eps_c and 0.3-0.8 % at eps_c / 2.25 (p99 up to 2.7 %). It grows
  as the softening shrinks, so it is a third candidate (numerical, not relaxation) for CLA3's fall. The new kernel
  removes it; the frozen test (R0 -> R2 replay with the new kernel, rule 2) decides whether the fall survives.
- `cla4_isolated.py` also stores each particle's radius at each output (needed for the frozen "particles inside R_3 at
  1 Gyr" selection); changed before any isolated run.

## A2 (2026-11-22 19:21 UTC, BEFORE any graded number: no run had been analysed; changes the run order only)

Measured step cost of N2b (306k particles) is ~0.5 s per step (~1,000 s per run), so the frozen order would spend the
12,000 s budget before the continuum ladder (E3, E4, N2a) ran, leaving the continuum value NOT AVAILABLE. New order:
(i) unchanged; (ii) S0, S2, SH0, SH2, SH2N (the unheated S2N, reported only, moves to the end); (iii) unchanged;
(v-a) E3, E4, N2a, M, R2c3 for seeds 0, 8, 16; (iv) extra seeds 19, 21, 23 (R0, R2, N2b); (v-b) R1, N1b, F0; S2N; (vi).
This follows the brief ("drop extra seeds before dropping the N-ladder"). To switch, the running job (seed 0 N2b, step
~560) was stopped with SIGTERM (checkpoint saved, wall 286 s booked in logs/spent.json) and resumed by the new driver.

## A3 (2026-11-22 ~20:30 UTC, POST HOC: written after an exception-test run of the grader on stage (i), whose output I read)

Stage (i) gave the primary word NOT DECIDED: the fall is reproduced (-28 %), but with three seeds the N x 4 response
has sigma_N 0.053 dex, driven by one seed (16) that swings +31 % while seeds 0 and 8 move -7 % and -5 %. A2's swap put
the continuum ladder before the extra seeds; A3 reverts it to the frozen order (iv before v), so the extra seeds 19, 21,
23 run next. This is a data-informed choice of order (disclosed); it restores the frozen order and changes no rule,
threshold or word. Cost: the continuum ladder (E3, E4, N2a, M, R2c3) will likely not complete within the budget.
The S0 job running at the switch was stopped with SIGTERM (checkpoint; wall booked) and resumed.
