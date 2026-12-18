# TCV1 — TVP-3 and the one-patch problem (frozen criteria)

Written and committed alone, 2026-12-17, before any script, number or output of this lane.
Information only. Adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED unchanged;
footings never pooled.

## Question

The flagship (v1.8, Sec. "Finite-sample estimator and the single-draw exclusion" and the open-
problems list) excludes a single classical draw *per galaxy* (RAR scatter 0.105 vs 0.056 dex) and
states that TVP survives "only as an ensemble or quantum/coarse-grained vacuum statement".
TSC1 (closure_2026_12_17/TSC1_tvp_a0_scatter) found the TVP field coherent over 11-51 Gpc and
~73 Gyr. That is larger than the de Sitter static-patch horizon c/H_Lambda (~5.4 Gpc) and the
age of the universe. **Can coarse-graining over everything an observer can see bring the local
a0 to the ensemble second moment, or does exact kappa = 1/2 need a0 to be read as a quantum
(Gibbs-state) expectation value?**

## Readings (declared now)

- **R-QE (quantum / Gibbs expectation).** a0^2 = Tr(rho_Gibbs |A|^2). No draw; kappa = 1/2 exactly
  if TVP-1/TVP-T/TVP-3 hold. Nothing to compute except the information item I1 below.
- **R-CG (classical, coarse-grained).** The field is a classical random field with the thermal
  correlator; the locally relevant a0^2 is the spatial mean of |A|^2 over a ball of radius R.
  kappa_local = (1/2) sqrt(mean |A|^2 / <|A|^2>), a random number. Evaluated at
  R = c/H_Lambda (the horizon: the largest region one observer can average over) and at
  R = 128 Mpc (the SPARC volume, what the a0 measurement actually samples).
- **R-1 (single coherent draw).** kappa_local = (1/2) |A| / sqrt(<|A|^2>), the R -> 0 limit.

Field forms as in TSC1: V (vector, cov delta_ij xi) and S (scalar gradient, cov -d_i d_j xi);
xi = thermal (vacuum-subtracted) massless correlator at T_dS in flat space. **Declared
approximation:** flat space is used out to the horizon, where de Sitter curvature is O(1); the
result is used only at order-of-magnitude level (the bite line below is set accordingly).

## Computations

- C1. Covariance of |A|^2 between two points: 2 sum_ij C_ij(r)^2 (Gaussian identity), V and S.
- C2. Variance of the ball mean of |A|^2 by Monte Carlo over 400,000 random point pairs in the
  ball (seed 1218); equivalent number of independent cells N_eff = 2/(3 v), v = relative variance
  of the mean (exact for the chi-square-3 limit: v = 2/3 at one point).
- C3. Spread of kappa_local: sd(log10 kappa_local) = sqrt(psi1(3 N_eff / 2)) / (2 ln 10) (Gamma
  approximation), checked against a direct Monte Carlo at R-1 (N_eff = 1).
- C4. Coincidence probabilities under R-CG at the horizon: P(|log10(kappa_local / 0.5)| < d) for
  d = 0.02, 0.05, 0.10 dex.
- C5. Correlation time tau_c vs the age of the universe (13.8 Gyr): if tau_c > age, time
  averaging cannot add independent cells (reported; not used to raise N_eff).
- I1 (information only, ungraded). Fraction f_cl of the one-point <|A|^2> carried by modes with
  Bose occupation n(k) > 1 (classical-like), V and S. Recorded to say how "classical" the field
  is; no verdict hangs on it. (While designing, a rough estimate gave f_cl ~ 0.35 (V) and ~ 0.01
  (S); that is why no bite line is put on it.)

## Verdict words (one-sided, wide of any plausible value)

- **CG-FAILS-TO-AVERAGE** if sd(log10 kappa_local) at R = c/H_Lambda exceeds 0.05 dex in both V
  and S. Then R-CG does not give exact 1/2: of the flagship's surviving readings only the
  ensemble / quantum expectation (R-QE) gives kappa = 1/2 exactly, and TVP-3 must name it.
  Lane word: **TVP3-NEEDS-QUANTUM-EXPECTATION**.
- **CG-AVERAGES** if it is below 0.01 dex in both. Lane word: **TVP3-COARSE-GRAINING-SUFFICES**.
- **CG-PARTIAL** otherwise. Lane word: **TVP3-UNDECIDED**.

## Checks (normal run must pass all; exit 1 on any failure)

- Y0 correlator closed form vs mode integral < 1e-6 (as TSC1 X0); xi(0) = 1/12.
- Y1 C1 at r = 0 equals 6 (V) and 6 (S, normalised) to 1e-12; C1 decreasing on [0, horizon].
- Y2 R-1 Gamma formula vs direct chi-3 Monte Carlo (1e6) < 1 %.
- Y3 N_eff finite and >= 1 at both radii, V and S; Monte Carlo standard error of v < 5 %.
- Y4 C4 probabilities in [0, 1]; tau_c and age reported.
- Y5 verdict word from the rules above only, at the TVP thermal length.
- Y6 wording: states that the per-galaxy exclusion is the flagship's and this lane adds the
  one-patch exclusion of R-CG; that kappa = 1/2 exact then rests on R-QE; no gate word moves.

## Declared MUTATE (KAPPA_TCV1_MUTATE=1)

Correlation length scaled down so that L_T = 1 Mpc (not TVP's). Expected: thousands of cells per
horizon, sd(log10 kappa_local) far below 0.01 dex, word CG-AVERAGES; Y5 and Y6 fail as declared;
exit 1.

## Files

`FROZEN_CRITERIA.md` (this, committed alone), `tcv1_one_patch.py`, `tcv1_one_patch.out`,
`tcv1_one_patch_MUTATE.out`, `tcv1_results.json`, `tcv1_results_MUTATE.json`, `TCV1_RESULT.md`.
