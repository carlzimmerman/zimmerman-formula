PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA22 (CCB1) departures from FROZEN_CRITERIA.md

Each one dated and labelled PRE- or POST-RESULT. None changes a word rule, a line, a deciding grader or a control
tolerance.

## D0 (PRE-RESULT, 2026-12-10, stated in the criteria themselves): folder and id

The brief named `closure_2026_12_10/CCB1_cluster_cold_budget/` and the id CCB1. The Path A decision (2026-11-30)
requires every Path A file under `particle_path_a/`, a PA id, the banner and commit subjects starting "PATH A
(quarantined):". The lane is **PA22 (CCB1)** in `particle_path_a/PA22_CCB1_cluster_cold_budget/`.

## D1 (PRE-RESULT, 2026-12-10, before any graded number): which DTA in the mean term

E4 writes the cosmic-mean term as lambda^3 / DTA and says "DTA = 9 pi^2 / 16 = 5.55". The record's turnaround recipe
(VG13's `r_ta_of`, the one that sets r_ta and M_b) uses the rounded 5.55. The mean term is the cosmic mean
X_c rho_b(z) (4 pi / 3) r^3, and through that recipe it equals X_c M_b lambda^3 / 5.55 exactly. So the code uses 5.55
for the mean term (it is the cosmic mean, as E4 intends) and 9 pi^2 / 16 = 5.551652 only where the solution's own
limit is checked (K1 iii). The difference is 0.03 % of the mean term.

## D2 (PRE-RESULT, 2026-12-10): solver settings for the eps family, and how the family is run

- The criteria fix the primary (PA14's cache, tau_max 1e4, n 600,000) but no settings for my own solves. The eps
  family runs at tau_max 3000, n 150,000 (`run_profiles.sh`, one solve at a time, each one thread). A timing trial
  at tau_max 1000, n 50,000 (eps = 1, 103 s, first caustic 0.3638) was run and deleted before any graded number.
  K1 (iii) still compares my eps = 1 solve with PA14's cache at 2 %.
- The family solves ran in their own background process while `pa22.py` was written and timed on planted shells
  (no record data graded). The graded run starts after the family is complete. "One thread" holds per process.
- For eps < 1 the single-stream branch keeps an excess over the mean that grows outward (delta ~ M^-eps), so Sigma has
  no finite limit there, while DeltaSigma does (a shell at r adds about M R^2 / r^5). The family is graded at the frozen
  lambda_max 30 like the primary; lambda_max 60 is printed beside each row as information. K1 (iv) stays frozen for the
  primary only.

## D3 (PRE-RESULT, 2026-12-10): lambda cap in the galaxy layout (E7)

E7 does not state how far the galaxy medium runs. The harness evaluates M(r) at radii far beyond x_ta (neighbour
terms), so the excess E(lambda) is held at its lambda = 30 value beyond 30 r_ta, the same truncation as the clusters'
lambda_max.
