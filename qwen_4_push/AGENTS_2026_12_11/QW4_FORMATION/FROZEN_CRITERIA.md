# QW4_FORMATION — FROZEN CRITERIA (committed alone, first)

Carl's decision wave, 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen selection.

This file is committed ALONE, before any script, number, Lean file or build output exists
in this folder, per the wave brief (qwen_4_push/AGENTS_2026_12_11/BRIEF.md).

## 1. The frozen question (astra handoff Task 3)

Source pins: qwen_4_push/instructions_from_astra/01_TASKS.md section 3 ("Dynamics and
observations") and astra_63_push/THEORY.md "Decisive next run". Decide whether the fitted
profile can actually FORM. Four sub-questions, each answered with its own words:

(a) EXISTENCE of the stationary split at fixed Q, proved SEPARATELY from uniqueness
    (uniqueness is already in THEORY.md via the strictly positive second variation;
    THEORY.md names "Existence, physical matching and stability of the coupled dynamics"
    OPEN).
(b) SHELL and ENERGY BALANCE with moving boundaries and varying mu, derived with the
    work terms THEORY.md says are required; the formal conservation check counts the
    phantom ONCE and keeps that counting.
(c) EVOLUTION of INDEPENDENT initial data through formation with the charge-label
    reduction Q_tau + V Q_x = 0, V = dX/dtau, X_tautau = -(1+lambda)/X^2 + W'(p(X)),
    tau = t sqrt(a0/r_M), STOP at loss of positivity, saturation, nonuniqueness or shell
    crossing unless an action-derived continuation exists (none is on the record, so a
    stop is a reportable result, not a failure).
(d) The six fitted static records (astra_63_push/compensated_results.json) are used as
    COMPARISON OUTPUTS ONLY. Initializing a run on a snapshot supplies no formation
    history and cannot close G0b. A successful fixed-time fit cannot certify transport.

Coordination (checked at runtime, re-checked before the result commit): sibling lane
QW4_G0B_FLUX owns the transport/flux-identity check dQ/dt = 4 pi R^2 (N Rdot - J_r);
sibling lane QW4_CARRIER_BUILD owns static snapshot admissibility (nonnegative carrier,
nondecreasing enclosed mass, endpoint inequality). Their results are CONSUMED if landed
on disk; otherwise their absence is recorded in DEPARTURES.md and neither check is redone
here. This lane does not grade the six snapshots on carrier admissibility.

## 2. Frozen equations, units and sign conventions

Dimensionless system (THEORY.md "The calculation" and "How to generate a candidate";
s-form cross-checked against closure_2026_12_10/DJN1_dynamic_join/RESULT.md and
astra_63_push/MOVING_CRITERIA.md premise H3):

- x = r/r_M, r_M^2 = G M / a0 (M the fixed point baryon mass); tau = t sqrt(a0/r_M);
  eta = mu r_M; T = 1 + Q; lambda = Q the charge label; V = dX/dtau.
- p = (Q - C)/x^2, |p| < 1 (strict subcap; saturation monitored, never crossed).
- W(p) = -|p| - log(1 - |p|); W'(p) = p/(1-|p|); W''(p) = 1/(1-|p|)^2.
- Split functional (fixed Q, minimize over C with matched boundary values on a finite
  annulus): F[C,Q] = int [ (dC/dx)^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2) ] dx.
- Euler equation (x-form, derived here and equal to the record's dimensional
  C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|) under r = x r_M):
      C_xx - 2 C_x/x = -eta^2 (Q - C)/(1 - |p|).
- Shell equation of the charge-label reduction:
      X_tautau = -(1 + lambda)/X^2 + W'(p(X)),   Q(x,tau) carried by labels,
  continuity Q_tau + V Q_x = 0; outward positive; gravity attractive.
- Second variation at a stationary split, carrier perturbation k with k vanishing at the
  boundary values: delta2 F = int [ (k')^2/eta^2 + W'' k^2 ] dx / x^2 (THEORY.md
  normalization), strictly positive for nonzero k => uniqueness of the stationary split
  at fixed Q (cited from THEORY.md, confirmed numerically here, not re-proved).
- Phantom counted ONCE: W appears once in F and W' once in the shell acceleration
  (THEORY.md "Check the sign by energy" kept verbatim in counting).

## 3. Frozen inputs and constants

- Benchmark stiffness mu = 198/Mpc, MKV1's CONDITIONAL constant-stiffness benchmark;
  the requirement mu R >= 200 applies to the static comparison geometry, not to every
  evolution run.
- a0: canonical 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled. MPC = 3.0857e22 m as in
  astra_63_push/unheld.py (rgk1_ko2B.py convention).
- Geometry anchor (read-only instrument): RGK1 node LMG = 10.75, ZG = 0.3, variant c,
  through closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py
  exactly as astra_63_push/unheld.py loads it: r_M and x_ta per footing are computed at
  runtime by the lane script from the record's own loader; the script asserts the record
  inequalities x >= 112, 198 R >= 200 per footing before using them. No float is hard
  coded in this criteria file.
- The six static records (rows c|m|p x {canonical, alt} of compensated_results.json,
  fields static.x_ta, static.original, static.T, static.carrier) are comparison targets
  only (section 1(d)).

## 4. Adopted closures (assumptions, flagged; physical matching stays OPEN)

THEORY.md names physical matching open. Two boundary closures are adopted for this lane
and labeled ASSUMED wherever used:

- BC1 (regular center): the inner material edge carries C(x_in) = 0; the functional
  density L(x) -> 0 as x -> 0 for a regular center (shown in REPORT.md), so the inner
  boundary work term vanishes.
- BC2 (moving outer edge): the outer material edge rides the outermost shell with no
  carrier flux through it: Neumann C_x(x_out) = 0.

A sensitivity run over alternative outer closures is NOT run; that is a named open step.

## 5. Frozen independent initial data (independent of the six profiles)

Geometry (all families): thick shell uniform in charge label,
    X(0, lambda) = [ a^3 + (b^3 - a^3) lambda/lam_max ]^(1/3),  lambda in (0, lam_max],
    a = R0/2, b = R0 (uniform-density cloud between a and R0). Labels on a uniform grid,
    N_lambda frozen at 240 for production runs (refinement study C6 uses 120/240/480).

- Family E1 (primary, "turnaround collapse"): V(0, lambda) = H X(0, lambda) with
      H = 0.9 sqrt( 2 (1 + lambdabar) / R0^3 ),   lambdabar = lam_max/2,
  i.e. 90% of the escape rate at the mean label: expansion, partial turnaround, collapse.
- Family E2 (calibration, "collapse from rest"): V(0, lambda) = 0. Free-fall dust;
  expected to exercise the stop monitors (its crossings are the planted cases of V2).

Frozen scales (footings converted separately, never pooled):
- Primary R0 = record turnaround scale of the benchmark cell (R = x_ta r_M / MPC, per
  footing, asserted >= 1.02 Mpc so mu R >= 200 at the benchmark).
- Scan runs: R0 in {0.5, 2.0} Mpc (E1, canonical footing only); lam_max in {50, 100}
  (lam_max = 100 primary, declared an O(1) choice declared here BEFORE running, with one
  amplitude variant, not tuned after the fact).
- mu-variation run: eta(tau) = eta0 (1 + 0.3 sin(0.5 tau / tau_c)), tau_c =
  sqrt(R0^3/(1+lam_max)), benchmark mu0 otherwise (feeds K-E2).

Integrator (frozen): velocity-Verlet on labels; dt adapted by the rules below; split
solver re-solved at every step from the current shell map (quasi-static coupling: the
polarization responds instantaneously to the instantaneous charge distribution).

- dt_max = 0.05 tau_c; dt_start = 0.002 tau_c; dt may grow while
  min_i (spacing_i/(|dV_i| + 0.1)) > 20 dt AND min_i (X_i/(|V_i| + 0.1)) > 20 dt,
  else halved; dt floor 1e-8 tau_c; step cap 200000; wall cap 600 s per run (a wall-cap
  termination is reported as a cap, never as admissibility loss).
- Split solver: damped Newton on a second-order finite-difference tridiagonal system,
  homotopy continuation gamma: 0 -> 1 in 10 steps from the trivial solution C = 0 (the
  unique solution of the gamma = 0 linear problem under BC1/BC2), Newton tolerance
  max|R| <= 1e-9 (relative to max(1, eta^2 max|Q-C|)), iteration cap 400 per step;
  damping enforces |p| < 1 - 1e-12 at every trial update. Failure within caps => the
  stop condition ADMISSIBILITY_LOST (section 6). Solver grid: stretched grid, N_x = 481
  points, sinh clustering k = 2.5 toward both edges (boundary layers of width ~ 1/eta);
  instrument validity checked by the Nx-refinement trajectory test (C6b) and by the
  manufactured-solution order test (C1) on a uniform grid.

## 6. Frozen stop conditions and margins (first to fire wins; name + numbers reported)

Evaluated every step, in this order; a stop is final unless an action-derived
continuation exists (none is on the record):

1. SHELL_CROSSING: X_{i+1} - X_i <= 0 for any adjacent label pair.
2. CENTRAL_FOCUSING: min_i X_i < 0.05 (r_M units).
3. SATURATION: max |p| >= 0.995 anywhere on the solver grid.
4. LOSS_OF_POSITIVITY: min_i (C_{i+1} - C_i) < -1e-10 max(1, C_max) (carrier enclosed
   mass nondecreasing beyond tolerance; transient monitor, distinct from the sibling
   lane's static admissibility grading).
5. ADMISSIBILITY_LOST: split BVP fails within iteration/homotopy caps, or |p| >= 1 is
   met despite damping.
6. NUMERIC_BREAKDOWN: any NaN/Inf in the state (instrument failure, reported as such,
   never as physics).

For every terminated run the REPORT prints: condition name, tau*, X_min, max|p|,
min C-slope, wall time, and the last admissible snapshot's provenance.

## 7. Frozen energy identity and conservation checks

    E_total(tau) = F[C,Q](tau) + E_shell(tau) - W_work(tau),
    E_shell = sum_i [ V_i^2/2 - (1 + lambda_i)/X_i ] dlambda,
    W_work  = int_0^tau [ L(x2) V(x2) - L(x1) V(x1) + dF/dmu * mudot ] dtau',

where L is the functional density, x1/x2 the moving material edges riding the
innermost/outermost shells (their velocities are the shell velocities), and the mu term
uses the envelope theorem at stationarity, dF/dmu = -int (C_x)^2/(mu^3 r_M^2 x^2) dx
(zero at constant mu). Derivation with all boundary terms written out is in REPORT.md.
Phantom counted once (section 2). Checks:

- K-E1 (constant mu, run R1): |E_total(tau) - E_total(0)| / max(|E_total(0)|, 1)
  <= 1e-4 through the whole window before the stop.
- K-E2 (varying mu, run R4): same with threshold 1e-3, with the dF/dmu mudot term
  INCLUDED. Necessity control K-E2nec: the same run with the mu work term dropped must
  show drift >= 10x larger (ratio measured and printed; a ratio < 10 is a FAIL of the
  necessity claim, not of the identity).
- K-E3 (TWIN, expected to break): phantom double-counted inside F (integrand 2 W(p))
  on run R1's schedule: drift must exceed 100x the K-E1 threshold. A twin that conserves
  would mean the identity check was vacuous; say so in DEPARTURES.md.

## 8. Frozen checks (each prints measured value and threshold separately)

Controls first (they validate the instrument before any claim):

- C1 manufactured solution: C_e = 1 - cos(2 pi (x-x1)/Lx) on [x1, x2] = [0.3, 5.0],
  eta = 10, Q_e constructed pointwise from the Euler equation by fixed point (to 1e-15),
  BC1/BC2-compatible. The solver must converge at SECOND ORDER: err(2N)/err(N) in [3, 5]
  and err(4N) < 1e-7 relative, N starting at 401.
- C2 vacuum control: Q == 0 => C == 0 recovered with max|C| < 1e-12.
- C3 exact witness (astra handoff 02_EXPLICIT_WITNESS.md, deliberately independent of
  the fitted grid): exact rationals b = 200, x = 112, T = 120, p = 1/(b^2 x^2 + 1),
  q = T - 1 - 3/4 - x^2 p, h = 3 - u, S = -h/b^2, D = -1/b^2, z = -u^2 + u^3/4,
  C = q - u z, Q = C + x^2 u^2 p, u = 1 - s in [24/25, 1]. Verified in EXACT rational
  arithmetic (fractions.Fraction, polynomial identities in u, zero residual demanded):
  (i) the record radial equation in s-form C''(s) + 2 C'(s)/u = -b^2 (Q-C)/(1-|p|)
  (MOVING_CRITERIA H3); (ii) h + b^2 S = 0; (iii) p/(1-p) = 1/(b^2 x^2); (iv) |p| < 1;
  (v) h >= 2 on the interval; (vi) C strictly positive at the inner face u = 24/25;
  (vii) Q(u=1) = T - 1. Any nonzero residual FAILS C3.
- C4 existence on a physical annulus: Q_test(x) = lam_max (x/x0)^3 (uniform-density
  charge, lam_max = 100, x0 the footing's x_ta) on the annulus [x0/25, x0], BC1/BC2,
  benchmark eta per footing. Multi-start Newton (3 starts: C = 0 homotopy, linear
  guess, seeded random perturbation) must converge to ONE solution (pairwise spread
  < 1e-8 relative), residual < 1e-9, max|p| < 1 with the margin printed. Run once per
  footing (canonical and alt, separately).
- C5 second-variation positivity: generalized eigenvalues of the discretized
  delta2 F operator (Dirichlet ends for k, THEORY.md normalization) strictly positive,
  lambda_min > 1e-6 (absolute, eta-dependent scale printed alongside), plus 200 seeded
  random carrier perturbations all with delta2 F > 0. Per footing.
- C6 continuity reconstruction (instrument validation): during a short E1 run ending at
  tau = 0.3 tau_c, reconstruct Q(x,tau) from the shell map on a fixed Eulerian grid and
  measure the continuity residual || Q_tau + V Q_x ||_inf at N_lambda in {120, 240, 480}:
  residual must decrease monotonically with refinement and by a factor >= 1.5 per
  doubling (measured exponents printed).
- C6b solver-grid trajectory refinement: one E1 step sequence rerun at N_x in {481, 961}
  over a fixed short window: outer-shell trajectory divergence < 1e-3 x span. Failure
  marks the stretched-grid instrument untrusted and downgrades every dependent number.

Claims:

- K-E1, K-E2, K-E2nec (section 7).
- V-runs R1..R7 (section 5 families at the frozen scales): one check per run, PASS iff
  the run terminates by a NAMED monitor condition (or the wall cap, reported as cap)
  with no NUMERIC_BREAKDOWN and no untuned rescue; the termination condition and its
  numbers are the finding either way. Runs: R1 E1 canonical const-mu; R2 E1 alt
  const-mu; R3 E2 canonical; R4 E1 canonical mu-variation; R5 E1 canonical R0 = 0.5 Mpc;
  R6 E1 canonical R0 = 2.0 Mpc; R7 E1 canonical lam_max = 50.
- V2 planted shell crossing (control + twin): at a designated step of the R3 schedule,
  manually invert one adjacent label pair (plant), then resume. CONTROL: the intact
  monitor must fire SHELL_CROSSING at that step. TWIN T1: same plant with the crossing
  detector disabled must NOT stop and must be caught only by post-hoc audit (twin
  expected to BREACH; recorded as BROKE_AS_MUTATED).
- V3 planted negative carrier density (control + twin): at a designated step of the R1
  schedule, replace the solved C profile with a planted array whose minimum slope is
  below the frozen tolerance. CONTROL: the intact gate must fire LOSS_OF_POSITIVITY.
  TWIN T2: the gate-relaxed variant (accepts negative slopes) must NOT fire (expected
  BROKE_AS_MUTATED).
- V4 six-profile comparison (outputs only): for each of the six rows, per footing
  (canonical rows compared only with canonical-footing runs, alt only with alt), report
  the turnaround-analog separation |X_turn - x_ta_row|/x_ta_row, where X_turn is the
  outermost-shell radius at its expansion-to-collapse turning point IF the run reached
  one before its stop; otherwise NOT EVALUATED with the stop condition named. Band for
  "reaches": 10%. ok = True only if some run on that footing lands inside the band;
  otherwise the check reports False WITH the measured separations (an honest negative).
  Stated in the reading whatever the outcome: this comparison certifies nothing about
  transport; G0b belongs to the sibling flux lane.

Counting: scientific checks = C1, C2, C3, C4 (one per footing, counted once with both
printed), C5, C6, C6b, K-E1, K-E2, K-E2nec, R1..R7 (7), V2-control, V3-control, V4 =>
20 checks. Twins T1, T2, K-E3 are reported separately with expected-fail status
verified, never folded into the 20. Every check prints measured value and threshold on
separate lines; the script ends with
    QW4_FORMATION COMPLETE: N/20 checks PASS.
and writes QW4_FORMATION_results.json.

## 9. Words (frozen vocabulary)

Verdict menu (this lane's overall word is assembled from them, scoped):
- FORMATION REACHES THE PROFILES (graded)
- FORMATION STOPS AT <named condition> (numbers)
- EXISTENCE OPEN (named step)
- NO-GO (scoped)
Lane words per the brief: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) /
REFUTED / NOT EVALUATED / STATEMENT FALSE. Expectations frozen BEFORE running, to be
rewritten from the measured readings afterwards (never pre-written as findings):
existence is expected to be demonstrated numerically with an exact witness, with the
analytic/Lean certification of the direct method left OPEN as a named step; uniqueness
is cited from THEORY.md and numerically confirmed; the formation runs are expected to
stop at a monitor condition (free-fall dust in a point-mass potential focuses), and the
six profiles are expected NOT to be reached by this route — if the measurements say
otherwise, the readings are rewritten from the numbers, not the other way round.

## 10. Environment, determinism, reproducibility

python 3.13.9 (Anaconda), numpy 1.26.4, scipy 1.14.1; no network; no fabrication.
Deterministic: numpy default_rng(20261211) for the only random draws (C5 perturbations,
C4 third start); everything else fixed by this file. Run from the repo root:

    python3 qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/qw4_formation.py \
        > qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/qw4_formation.out 2>/dev/null

Committed .out files are generated with stderr suppressed. Peak RSS and wall time are
printed. Scratch stays in _scratch/ inside this folder and is NOT committed.

## 11. Deliverables and commit discipline

Deliverables: this file; REPORT.md; qw4_formation.py (+ formation_lib pieces inside it);
captured .out files; QW4_FORMATION_results.json; twins and controls (as run flags and
records inside the same script, with their .out captures); DEPARTURES.md (D1..Dn);
SOURCES.md (every record file read, with commit pin). Pathspec-only git add of files
this lane created; git diff --cached --name-status checked before every commit; foreign
staged entries unstaged (worktree untouched); index.lock polled in a bounded loop, never
deleted while live; on a commit timeout check git log --oneline -3 --
qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION before retrying. No absolute repo paths
inside committed outputs. No record file, closure file, astra_63_push file or sibling
folder edited. Every deliverable file ends with the termination line verbatim:

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
