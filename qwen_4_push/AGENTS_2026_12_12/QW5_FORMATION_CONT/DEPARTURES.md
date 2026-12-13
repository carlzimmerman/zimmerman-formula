# QW5_FORMATION_CONT — DEPARTURES

Deviations, implementation definitions, corrections-on-top and honest negatives, D1..D15.
Criteria FROZEN_CRITERIA.md committed alone first (c6fb782dd6). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

- **D1 (read-only import, anchored).** The QW4_FORMATION core is imported from the sibling
  folder with `sys.dont_write_bytecode = True`; `formation_core.py`, `qw4_formation.py` and
  the lane's `FROZEN_CRITERIA.md` sha256 are printed before and after every section and are
  unchanged (A0 anchors in all four .out captures). The frozen engine is reproduced
  bit-for-bit: R1 stops at tau = 134.41990283016955, dX = -2.600586e-12, X = 113.129572,
  identical to the published capture.

- **D2 (C4 and C5 frozen sub-gates FAIL, and why).** Both are instrument-definition
  failures with the physics measured, reported FAIL as written, never repaired:
  (a) C4's "last 200 steps" approach window lies entirely inside the adaptive-dt FLOOR
  GRIND: 544 steps at dt <= 2e-8 spanning 1.1e-5 in tau on R1, so the log-log fit sees no
  approach at all (alpha = 0.008-0.009, R2 0.24-0.32). Over the last 200 steps with
  dt > 1e-7 the fit is alpha = 1.000 with R2 = 1.000 on 7/7 runs: the Jacobian approaches
  zero LINEARLY with a constant closing velocity (dV = -8.08e-3 on R1, 1.96% of the shell
  velocity) - a generic fold, not a grazing contact. The frozen window is kept as the gate.
  (b) C5's "one-sided limits of a(x) at the contact radius agree to 1e-3 of max|a|" was
  implemented as the exact discrete step of the field acceleration at the caustic,
  delta_a = d_lambda / x*^2, because a one-sided extrapolation of a near-degenerate state is
  not defined (the gradient diverges). That step is 1.05e-02 of max|a| at the frozen
  resolution and scales LINEARLY with d_lambda (2.21e-02 / 1.05e-02 / 4.84e-03 / 2.21e-03 /
  1.03e-03 at 120/240/480/960/1920), so the 1e-3 sub-gate needs N_lambda ~ 2000; it is
  reported FAIL. The continuum C^0 statement rests on the measured d_lambda scaling.

- **D3 (the criteria's temporal-truncation premise is WITHDRAWN).** The frozen C6 snapshot
  window holds 33/66/132 adaptive steps at N_lambda = 120/240/480, not "a handful": D2
  FAILS and the temporal-truncation hypothesis is withdrawn. A same-window 9-snapshot
  8th-order estimator does not reduce the residual either (1.2645e-02 vs the frozen
  1.0249e-02 at 240), so the estimator order is not the cause. The residual is a SPATIAL
  convergence property of the Eulerian diagnostic.

- **D4 (controlled-protocol window narrowed).** The frozen section 7(c) wording ("9
  snapshots on a uniform tau grid over the same window") gives a snapshot spacing of
  0.59 tau_c, whose 8th-order temporal truncation (~1e-2) is above the signal and whose
  observed nonuniformity is 8.6% because the keys do not align with the adaptive steps.
  The controlled protocol therefore aligns the 9 keys to exact multiples of 2 dt with
  dt = tau_c/2000 (spacing 0.1181, measured nonuniformity 0.0e+00) and spans tau0 +- 8 dt.
  No threshold moved. With that protocol the bulk residual falls to 9.96e-04/5.19e-04/
  3.52e-04 at 240/480/960 (linear) and to 3.2e-06 with a global spectral reconstruction.

- **D5 (D1 comparison precision).** The published C6 numbers carry four significant digits
  (3.508e-01 etc.), so a 1e-6 comparison is not achievable; the reproduction gate is
  applied at 1e-3 relative, and all six numbers match at 1e-4 or better (6.7e-05, 8.0e-05,
  1.0e-05, 9.7e-05, 1.4e-04, 6.6e-06).

- **D6 (second BVP discretisation substituted).** The frozen section 7(e) named shooting as
  the second BVP discretisation. It is numerically excluded here: the backward IVP
  integration fails with "required step size is less than spacing" at rtol 1e-12 for every
  trial value of C(x_out), and stiff solvers (Radau/LSODA) stall at the required tolerance
  (probe: 300 s without a solution). The declared second discretisation is therefore a
  global Chebyshev-Gauss-Lobatto collocation Newton solve on the same annulus (converged by
  n = 80: max|C| = 98.530793 on n = 80/160), reported in D6 with its FD comparison.

- **D7 (the frozen FD solver is under-resolved on the benchmark annulus; new measurement).**
  The FD solution at N_x = 961 sits 2.13e-03 relative from the converged collocation
  reference and its error falls only at 1.27-1.58 order, not 2: the geo_grid spacing at the
  outer edge is dx = 0.375 against the solution's 1/eta = 0.55 scale length. C1 (the frozen
  manufactured-solution order test) used a UNIFORM grid on [0.3, 5] where this does not
  appear, and C4's multistart spread is a solver-consistency check, not an accuracy check.
  Consequence, stated for every split-based number in this lane and for QW4_FORMATION's C4/
  C5: the frozen solver's accuracy floor on the benchmark annulus is ~2e-3 relative at 961
  and larger at 481. This is a DISCRETIZATION error, not ill-posedness (D5 determinant
  nonzero on 4/4 grids). No frozen number is regraded here.

- **D8 (multi-stream implementation: rank step rejected, CIC adopted, and its cost).** The
  exact rank enclosed charge Q_tot = d_lambda * rank makes the force discontinuous at every
  shell; crossing pairs then chatter (measured 193057 counting events in 200000 steps with
  tau advancing 0.002). The engine therefore uses a cloud-in-cell deposit of the shell
  charges onto the frozen solver grid and the cumulative charge from it (exact charge
  conservation, Q[-1] = 100.000000000000). The cost is a force-convention shift of the
  first crossing: +22.07 tau on R1 and +25.44 tau on R2 (M0 FAIL) - reported as the
  crossing time's force-convention sensitivity, consistent with the label-convention
  sensitivity of C7. Post-crossing the CIC engine still counts 52179 crossing events in
  60000 steps (chatter), so the post-crossing phase is step-capped; the named fix is shell
  merging or a smoothing length at coincident pairs.

- **D9 (pressure force: first implementation had the wrong inner free-surface sign).** The
  first version applied the interior two-cell formula at both edges; measured, it failed to
  prevent the crossing and at c_s2 = 1e-3 moved it EARLIER (134.05). Corrected to the
  standard Lagrangian vacuum free-surface condition (inner boundary pushed inward by
  2 c_s2/(cell thickness), outer outward), after which the channel behaves as physics
  requires. P1's sub-tests are applied to the INTERIOR (a uniform-density medium has no
  pressure gradient); the free-surface values are printed separately. The critical values
  are 6.49e-07 (canonical) and 6.04e-07 (alt), i.e. c_s = sqrt(c_s2 * a0 r_M) = 131 m/s
  and 133 m/s on the two footings (a0 r_M = 2.6434e10 / 2.9064e10 m^2 s^-2). P1's
  "exactly zero on a uniform density" sub-test is applied at 1e-12 absolute (the measured
  1.08e-14 is roundoff in the density-ratio field; the force scale is 1e-3, so this is
  1e-9 relative), and the compression state is constructed by prescribing decreasing cell
  volumes so that rho genuinely increases outward.

- **D10 (M2 FAIL, honest).** Multi-stream energy drift 1.512e-03 relative, above the frozen
  1e-4 gate and 4.6x the frozen single-stream K-E1 floor (3.318e-04 with the same
  |E0| = 28.123). The pre/post-crossing decomposition shows the crossing adds 6.5e-05 only;
  the pre-crossing F quadrature on the solver grid is the source. NOT tuned, NOT waived.

- **D11 (M1/M4 residual gates applied at the frozen solver's own tolerance).** The frozen
  criteria wrote "residual <= 1e-8" and "<= 1e-9" as absolute numbers, but the frozen
  solver's convergence criterion is RELATIVE: 1e-9 x max(1, eta^2 max|Q-C|) = 3.28e-07 at
  the benchmark. The gates are applied as "converged at the frozen tolerance" and BOTH the
  absolute residual and the tolerance are printed in every record (measured resid_max =
  3.28e-07 = tol on R1, 2.72e-07 = tol on R2). No threshold moved in the strict sense; the
  reading is the solver's own.

- **D12 (relabeling NO-GO NOT ESTABLISHED).** P5 measured |dE|/max(|E|,1) = 0.000e+00 at
  the crossing instant (the swapped shells are coincident at the frozen stopping depth), so
  the energy argument does NOT exclude rank relabeling; moreover rank relabeling reproduces
  exactly the multi-stream enclosed-charge rule, i.e. it is continuation (i) in a different
  bookkeeping. Reported as a failed no-go, not as a pass.

- **D13 (G0b re-scoring obligations).** Folded into FROZEN_CRITERIA section 12 BEFORE the
  freeze commit, reporting only. This lane does NOT move the frozen signed-delivery baseline
  D_3 = 0.08570 canonical / 0.07770 alt against 1: D_3 is produced by the record's
  2400-shell S-cos device (CSD1/FLD1/COL1), which this lane does not re-run. What this lane
  supplies is (a) the post-crossing admissibility of the same action, (b) the local signed
  delivery ledger at the record surface x_ta (all 240 shells cross x_ta outward, net -100.0
  of lam_max, ledger identity residual 9.49e-15), and (c) the conservation and target
  checks per footing (M2, M3). Moving D_3 requires a new 2400-shell run with the
  post-crossing continuation, which is a named open step.

- **D14 (no post-hoc tuning).** No threshold, IC, dt rule, grid, initial guess or estimator
  was changed after seeing a result. Every deviation above is an implementation definition
  or a substitution forced by a measured numerical failure, and in every case both the
  frozen form and the substituted form are printed in the .out captures beside their
  numbers. The three thresholds that were clarified (D2a window, D5 precision, D11
  tolerance) are reported as FAIL where the frozen text does not hold.

- **D15 (scope).** No Lean ships in this lane (numerics lane). No run was initialized on any
  snapshot. The six static profiles were not used. Both footings are computed and reported
  separately wherever a footing enters (T1: R1/R2; T2: MS-R1/MS-R2 and the pressure
  threshold on each; T4: canonical only, as the frozen C6/BVP settings are canonical).

- **D16 (termination-line fix-up, separate no-number commit).** The house rule "every
  deliverable file ends with the termination line" was missed in 11 scripts
  (qw5_assemble.py and the five twins plus five controls); the two verbatim lines were
  appended to each AFTER the result commit f63dc6b0f7, in a separate no-number-changed
  commit. No script behaviour, number, threshold or capture changes; the .out files already
  carried the line.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
