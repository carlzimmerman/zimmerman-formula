# DR4BR1 AMENDMENT A1 (2026-11-25, pre-data, after run 1 and before any DR4 byte exists)

Run 1 (`run1.log`, `dr4br1.out`, `dr4br1_results.json`, kept as `*_run1*`) passed K1-K3 and failed K4 (load-bearing) and
K5 (reported). Both failures are findings about the lane's own design. Nothing below touches any frozen scoring.

**(a) The external field was fed in as a Newtonian field. It is an observed field.** The pre-registration's primary
field 1.778e-10 m/s^2 is the Milky Way's observed acceleration at the Sun. Inside the law the source term must be its
Newtonian equivalent y_e, the solution of nu(y_e) y_e = 1.778e-10 / a0, as D2's solver (`y_newton_from_obs`) and owner
decision 2026-11-12 (the actual-field reading) both do. Run 1 used 1.778e-10 / a0 directly, which overstates the
field's suppression. From A1 on, y_e is solved per footing and kernel and printed.

**(b) The bare law's template is the field solve, not the algebraic formula.** Section 3's algebraic formula ignores the
curl part of the field. The record's own two-body QUMOND solver (`doors_push_2026_10_22/D2_wide_binary_fork/qumond_fft.py`,
used read-only) returns a_rel / a_N for a pair as a function of y_tot = G M / (s^2 a0), y_e and the angle only, so one table
in (ln y_tot, theta) per footing covers every pair. From A1 on:
- **T_L (primary)** = the QUMOND field solve with the pre-registration's kernel since Amendment 8, nu(y) = 1/(1 - exp(-sqrt y))
  (the solver's module-level nu is replaced in memory for this; its file is not edited), table y_tot in [1e-3, 1e2] (31
  log-spaced points), theta in {0, 15, 30, 45, 60, 75, 90} degrees, the solver's default grid (N 192, m 8); per pair,
  bilinear in (ln y_tot, theta) with theta = min(psi, pi - psi), equal masses (q = 1, a stated approximation).
- **T_L,simple** (variant, information) = the same with the solver's own kernel nu = (1 + sqrt(1 + 4/y)) / 2 (D2's).
- **T_L,alg** (information) = run 1's algebraic formula with y_e corrected as in (a).
- K5 applies to T_L (primary). Control K6 (new, load-bearing): the table reproduces D2's orientation-averaged gamma_v at
  20 kAU, 1+1 Msun, primary field, simple kernel (1.175 canonical / 1.210 alt) to 0.005 when computed with the simple
  kernel and D2's y_e convention.

**(c) The profile rule cannot name the Newton branch as written.** The chain's template at large xi (>= 0.3 pc) is flat,
the same as T_N, so T_N is never better than T_S(best xi) by 9 (Amendment 14(e)'s point). From A1 on, with chi^2_S(best)
the minimum over xi and chi^2_S(floor) the value at the floor:
- **BN** if chi^2_L - chi^2_N >= 9 and chi^2_S(floor) - chi^2_N >= 9. The chain then stays alive only at large xi; its
  lower bound on xi (the smallest xi with chi^2_S - chi^2_N <= 4) is reported with BN.
- **BS** if chi^2_S(best) <= chi^2_N - 9 and chi^2_S(best) <= chi^2_L - 9.
- **BL** if chi^2_L <= chi^2_N - 9 and chi^2_L <= chi^2_S(best) - 9.
- Otherwise unresolved. Rejection (p < 0.0027) and the contamination condition of section 2 are unchanged.
- K4 becomes: synthetic data from T_N, T_S(floor) and T_L at N = 30,000 are named BN, BS and BL in >= 90 % of 200 draws
  each, per footing.

**(d) Not changed:** the branch table of section 1, the follow-on list of section 4 (its numbers are filled by the A1
run), MUTATE (T_L replaced by T_S(floor); K4 must fail), and everything frozen outside this lane.
