# RGR1 record check (written before any RGR1 number; pin e8c64595a2)

A TEST lane. Adopts nothing. kappa = 1/2 and 5.41 FITTED. Form B (RTS1), rule 6 and P9 stay ADOPTED. Footings never
pooled (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Cold dark energy is a gravitating field component, never a
particle. Lane id RGR1 checked free: `ls closure_2026_12_07/` and `git log --oneline -20` at e8c64595a2 show no RGR1.

## What the record already holds

- **GDS1** (`closure_2026_12_07/GDS1_gradient_dispersion_term/`, result 8d2b3d2037): the term -xi^2 (grad Theta)^2 is
  rho_tau -> rho_tau + D k^4 / K in X3's PN system; omega^2 = (rho0 + D k^4/K)(k^2/chi - K); GRADIENT UNSTABLE at P9
  (the second factor is -K mu_K^2/(k^2 + mu_K^2) at M_theta = 1). Its stage 3 (1+1D fold / saturation) was NOT RUN.
  `disp` there is X14B's copy (x14b_grade.py:106-126 at 9180e3f7ec) of X14's (x14_caustic_completion.py:107-132).
- **X14** (`rebuild_2026_10_22/X14_caustic_completion/`): class table. C1 (K^2 / (box phi)^2, PN term
  -(B/2K) sigma_zz^2, rho_tau -> rho_tau + B k^2/K): PASS-WITH-BOUND, FT COND, window non-empty at mu_K = 0.1 per Mpc
  (beta <= 1.0e-5). C2 (higher-spatial-curvature potential, Poisson -k^2 (1 + s l*^2 k^2) dphi = K drho): 3 DOF,
  s = +1 PASS, s = -1 FAIL (pole at k = 1/l*), FT FAIL ("sheet kick unchanged; codim-1 needs lambda != 1, i.e. C1").
  Folds there are ANALYTIC: F2 (cold zero-charge stream crossing a thin sheet folds at tau_f = w/(K Sigma_b), half the
  turnaround; charged: J = 1 - (K Sigma/w) tau + omega_p^2 tau^2/2, fold iff omega_p tau_f <= 1/sqrt 2), F4 (spherical
  shells), the flux cap |K P| < a0 (F1a). Label equation F1d: J_tt = -K rho_b J + K rho_tau0 (M_L - 1) (mu_K = 0).
- **X14B** (`closure_2026_12_05/X14B_fold_completions_clebsch_solid_vector/`): C1 at P9: beta_max(P9) = 1.005e-25,
  window EMPTY (beta_min 2.0e-6 / 2.2e-6). Fold speeds used there: W_KMS = 68.75, 74.8 km/s.
- **DOF1** (`closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/`): a unitary-gauge Dirac-Bergmann count
  of form B ALREADY EXISTS: linear per-Fourier-mode on Minkowski (R1 Dirac, R2 gauge-fixed determinant, library
  `dof1_lib.py`) plus the nonlinear frozen-coefficient (N, P) block symbol S (R3): 30-dim phase space per point,
  6 FC + 12 SC, count 3, at mu_K = 0 and P9, both sides of the stiffness switch. Not covered there: any regulator.
- **RTS1**: at P9 the law's reduction from the action holds at mu_K = 0, so the galaxy regime rests on rules 4 and 6.

## Is there a record 1+1D numerical fold solver for form B? (searched before writing any code)

`git grep -l -i -E "1\+1D|cold_fold|lagrangian sheet|sheet kick" -- '*.py'` and `git ls-files | grep -i fold/1p1d`:
- X14 / X14B: no numerical solver; F2 / F4 are closed forms (sympy).
- `cq_lanes_2026_11_04/CQ6_past_first_caustic/cq6.py`: a planar Lagrangian solver, but of **v3s's P(X) dust** with
  AZ14's quartic regulator (a different equation set; its own label NOT EVALUABLE).
- `ac2q_postfold_2026_11_06/`: codex post-fold work on the AC2q native wave system (v3s era), not form B's PN system.
- `fable52_push/COL1_clock_collapse/`: spherical reduced system of an earlier action (A), not form B + C1/C2.
- No codex "cold_fold" file exists.

**So no form-B 1+1D solver exists.** RGR1 writes a minimal one: X14's own F1c planar Lagrangian label system (the
equations X14 derived the folds from), integrated numerically, with the regulators added in the PN form X14 graded.

## The outside model's claims (to be graded, not assumed)

- +(alpha/2)(div a)^2 (Horava-type) gives 3 DOF, no ghost;
- the second factor becomes K (alpha k^4 - mu_K^2) / [(k^2 + mu_K^2)(1 + alpha k^2)], so omega^2 -> +rho0 K at high k;
- sub-mm inverse-square-law tests force sqrt(alpha) <~ 50 um.
Coordinator note: this is X14's C2 with s = +1; rho0 multiplies everything, so on Minkowski at P9 omega^2 = 0.

## The inverse-square-law input (fetched before any number; abstracts read 2026-12-07)

- Lee, Adelberger, Cook, Fleischer, Heckel, PRL 124, 101101 (2020), arXiv:2002.11761: data at "separations between
  52 um and 3.0 mm"; "limiting with 95% confidence any gravitational-strength Yukawa interactions to ranges
  < 38.6 um". DOI 10.1103/PhysRevLett.124.101101.
- Kapner et al., PRL 98, 021101 (2007), arXiv:hep-ph/0611184: inverse-square law holds (|alpha| <= 1) "down to a length
  scale lambda = 56 um" (95 %).
- Mapping (by hand, checked in the script): C2's Poisson factor (1 + l^2 k^2) gives, for a point mass,
  phi = -(GM/r)(1 - e^{-r/l}): a Yukawa with alpha_Y = -1, lambda = l. The abstracts give the bound for
  gravitational strength / |alpha| <= 1 without naming the sign; treating it as covering alpha_Y = -1 is an ASSUMPTION
  stated here. Bound used: l <= 38.6 um (Lee 2020); Kapner's 56 um printed beside it.
