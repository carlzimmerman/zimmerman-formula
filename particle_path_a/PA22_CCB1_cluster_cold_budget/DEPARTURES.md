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

- The criteria fix the primary (PA14's cache, tau_max 1e4, n 600,000) but no settings for my own solves. A timing trial
  at tau_max 1000, n 50,000 (eps = 1, 103 s, first caustic 0.3638) was run and deleted before any graded number. A first
  family run at tau_max 3000, n 150,000 needed several minutes per iteration (about two hours for the family); it was
  stopped during its first solve, before any profile was written. The family runs at **tau_max 1000, n 50,000**
  (`run_profiles.sh`, one solve at a time, each one thread). The last resolved radius is then lambda_a about 0.0125; below
  it the FG84 inner slope is used. With VG13's M3 r_ta range 5.7-14.3 Mpc, the outer band sits at lambda >= 0.12 and the
  mid band at lambda >= 0.027 on every M3 cluster; the inner band reaches lambda 0.0126, at the edge of that range. K1 (iii) still
  compares my eps = 1 solve with PA14's cache at 2 % on [0.01, 1].
- The family solves run in their own background process. `pa22.py` was written and timed on planted shells meanwhile
  (no record data graded). The small-eps solves are slow (eps = 1/2 needed about 15 iterations at about 100 s each).
  So `pa22.py` builds the record-only shell basis (no profile, no grade) while the family finishes. It then waits for
  the family's ALLDONE line and only after that loads every profile and runs K1 (iii), the budget and every grade. That
  makes two single-thread processes at once for part of the run; "one thread" holds per process.
- For eps < 1 the single-stream branch keeps an excess over the mean that grows outward (delta ~ M^-eps), so Sigma has
  no finite limit there, while DeltaSigma does (a shell at r adds about M R^2 / r^5). The family is graded at the frozen
  lambda_max 30 like the primary; lambda_max 60 is printed beside each row as information. K1 (iv) stays frozen for the
  primary only.

## D3 (PRE-RESULT, 2026-12-10): lambda cap in the galaxy layout (E7)

E7 does not state how far the galaxy medium runs. The harness evaluates M(r) at radii far beyond x_ta (neighbour
terms), so the excess E(lambda) is held at its lambda = 30 value beyond 30 r_ta, the same truncation as the clusters'
lambda_max.

## D4 (PRE-RESULT, 2026-12-10, before any graded number): r^-2 shells in the bases

The first graded run built the S1 basis with VG13's constant-density shells on 121 nodes. Its own resolution check
(121 against 241 nodes, 6 M3 clusters; a check I added, not one of the frozen controls) read 0.49 % at bins 3-7
against my 1e-3 line. Constant-density shells approximate an r^-2 to r^-3 profile poorly where a shell is tangent to
the line of sight at R. The run was stopped during the basis, before any profile was loaded or any band, Z or budget
was printed; its partial basis was deleted.

Fix: both bases (the medium's lambda shells and S1's shells) use shells whose density goes as r^-2 inside each shell,
with the shell's mass fixed. Their Sigma is closed-form, Sigma(R) = 2A/R [atan(l2/R) - atan(l1/R)],
l_i = sqrt(max(r_i^2 - R^2, 0)), A = M / (4 pi (r2 - r1)). The rest of VG13's route is unchanged (same grid, same phi
nodes, same trapezoid, read at RC). Added checks:
- the r^-2 shells reproduce an exact SIS (DS = pi A / R) to 1e-3;
- S1 on 241 nodes against 481 nodes, 1e-3 at bins 3-7;
- the medium basis on 161 against 321 lambda nodes, 1e-3.

The frozen K1 (i) (the planted uniform shell against VG13's analytic and own shells) and K0 (b) (VG13's uniform (e2)
shells) still run with uniform shells. A timing trial on three M3 clusters, before the relaunch:
- uniform shells, 121 / 241 nodes against r^-2 at 481: 0.2-0.3 % / 0.03-0.08 %;
- r^-2 shells, 121 / 241 nodes against r^-2 at 481: 0.03-0.08 % / 0.006-0.011 %.
