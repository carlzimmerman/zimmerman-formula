# QW5_FORMATION_CONT — FROZEN CRITERIA (committed alone, first)

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT, wave 2026-12-12. Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings
never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, judged
separately at every step. P14 and P16 are postulates pending screen selection.

This file is committed ALONE, before any script, number, JSON, twin or build output
exists in this folder, per qwen_4_push/AGENTS_2026_12_11/BRIEF.md (every rule applies
in full, with this wave's termination line).

## 1. The frozen question

QW4_FORMATION (commit f162bb221e) stopped 7/7 evolution runs at SHELL_CROSSING and left
its C6 continuity check flat under refinement. This lane decides what that stop IS and
whether the same action continues through it. Four tasks, frozen here:

- **T1 — characterize the crossing exactly.** Which quantity degenerates (the Jacobian
  of the charge-label map); is it a coordinate caustic or a physical singularity
  (invariant test); what is conserved through it; and what the continuum limit of the
  stopping time is (QW4_FORMATION D14 leaves tau* resolution-dependent).
- **T2 — at least two action-derived continuations**, each with numbers and a
  stationarity argument under the SAME action: (i) multi-stream superposition in the
  same action; (ii) the conserved-fluid pressure channel derived in QW4_CHART_DENSITY
  (p_b = m rho' - rho; layer stress), switched on before the crossing.
- **T3 — or a scoped no-go for a named continuation family**, each member excluded by
  an energy/dominance argument. This lane runs T2 and T3 together: the A-slot pressure
  channel and the relabeling channel are frozen as candidate NO-GO families and are
  excluded (or not) by exact statements; a failed exclusion is an honest OPEN.
- **T4 — C6 diagnosis.** Rerun the frozen C6 protocol at N_lambda = 120/240/480/960
  with TWO independent reconstruction discretizations (frozen spline+FD vs global
  spectral), and rerun the underlying split BVP at N_x = 121/241/481/961 with TWO
  independent discretizations (frozen FD Newton vs shooting). Decide: ill-posed BVP
  (operator/BC mismatch) or wrong discretization/diagnostic. Report convergence orders.

Frozen outcomes: **CONTINUATION EXISTS (witness + numbers) / NO-GO (proof for a named
family) / OPEN (exact step).**

Read-only sources, taken as-is and never edited: qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION
(full lane, and its scripts imported read-only — see section 11), QW4_CHART_DENSITY
(conserved-fluid A-slot channel), astra_63_push/CLOSURE.md step 5, astra_63_push/THEORY.md
(force assumptions), astra_63_push/MOVING_CRITERIA.md H3. SOURCES.md pins every file.

## 2. The frozen system (unchanged; only the continuation sector is new)

Dimensionless local system exactly as QW4_FORMATION FROZEN_CRITERIA section 2 (THEORY.md,
MOVING_CRITERIA H3):

- x = r/r_M, r_M^2 = G M / a0; tau = t sqrt(a0/r_M); eta = mu r_M; T = 1 + Q; lambda = Q.
- p = (Q - C)/x^2, |p| < 1; W(p) = -|p| - log(1-|p|); W'(p) = p/(1-|p|).
- F[C,Q] = int [ (C_x)^2/(2 eta^2 x^2) + x^2 W(p) ] dx; Euler equation
  C_xx - 2 C_x/x = -eta^2 (Q-C)/(1-|p|); BC1 C(x_in) = 0, BC2 C_x(x_out) = 0
  (adopted closures, flagged as in QW4_FORMATION D1).
- Single-stream shell equation: X_tautau = -(1 + lambda)/X^2 + W'(p(X)); the label
  lambda is the enclosed charge at that shell.
- Phantom counted ONCE; kappa = 1/2; 5.41 and L* FITTED; nothing here derives them.

Benchmark geometry (record-pinned, loaded at runtime through the record's own loader
rgk1_layout_eval.py at LMG = 10.75, ZG = 0.3, variant c; record inequalities x >= 112
and mu R >= 200 asserted before use): canonical x_ta = 112.12474168671008, r_M =
2.824006e20 m, eta = 1.812078878865951; alt x_ta = 123.272717, eta = 1.648361. These
are the QW4_FORMATION production numbers; no new constant enters.

## 3. Frozen instrument (read-only import, anchor-checked)

The QW4_FORMATION engine is imported, never copied and never edited:
`sys.dont_write_bytecode = True; sys.path.insert(0, qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION);
import formation_core as fc`. Its sha256 is printed before and after every section and
must be unchanged (anchor check A0). The lane's own engines SUBCLASS fc.Engine or
re-implement only the acceleration and the energy bookkeeping; the frozen SplitSolver,
monitor order, dt rules, step cap and split tolerances are reused unchanged.

Continuum extensions (new code, declared here):
- **Q_tot(x)** in the multi-stream sector = d_lambda * rank(x), the number of shells at
  or below x times the per-shell charge (the enclosed charge, NOT the material label).
- **a(x)** = -(1 + Q_tot(x))/x^2 + W'(p(x)); a is a function of position only (single
  field), which is what makes it multi-stream legal.
- **rho_i** (charge density of shell i) = d_lambda / (X_i^2 (X_{i+1} - X_i)) up to the
  constant 4 pi (the constant cancels in every log-derivative).
- **c_s2** = a declared dimensionless sound speed squared, in units of a0 r_M (the
  reduced system's specific-energy unit: the Newtonian potential is -(1+Q)/x, so
  specific energy ~ 1/x).

## 4. T1 protocol — the crossing, measured

All seven frozen runs (R1..R7) are re-run with the frozen configs at the frozen
resolutions (n_lambda = 240, n_x = 481; R7 lam_max = 50). Per-step audit records the
full label array, the velocity array and the field diagnostics.

- **Jacobian**: J_i = (X_{i+1} - X_i)/d_lambda, i = 1..N-1; J_min = min_i J_i;
  contact pair k = argmin_i J_i; contact X = X_k.
- **Contact type**: dV = V_{k+1} - V_k; REL = |dV| / max(|V_k|, |V_{k+1}|, 1e-12).
  **GRAZING** if REL < 1e-2, else **GENERIC**. Frozen before running.
- **Approach law**: over the last 200 steps before the stop, least-squares fit of
  log|J_min| against log(tau* - tau); report exponent alpha and R^2.
- **Invariant test** (coordinate caustic vs physical singularity). At the last
  admissible state, on a fine Eulerian grid straddling the contact radius:
  (a) field boundedness: max|C|, max|C_x|, max|p|, max|a(x)| finite, with
      max|a| <= 0.05 and the blow-up ratio max|a(stop)| / max|a(tau = 0.3 tau_c)| <= 2;
  (b) field continuity: one-sided limits of a(x) at the contact radius agree to
      <= 1e-3 of max|a| (a is C^0 through the caustic);
  (c) density exponent: local fit of |dQ/dx| against (x* - x) near the contact radius,
      exponent beta; **integrable** if beta <= 0.9 (beta < 1 keeps Q(x) continuous).
- **Resolution ladder** (closes QW4_FORMATION D14 as far as this lane can): R1 config at
  N_lambda in {120, 240, 480, 960}, all else frozen; report tau*(N), J_min(N), d_lambda,
  contact depth, and a least-squares extrapolation of tau* against d_lambda (linear in
  d_lambda) with its residual.
- **Charge continuity through the crossing**: at the first post-crossing multi-stream
  state, max_x |Q_ms(x) - Q_ss(x)| over the bulk (common material span shrunk 5%) must
  be <= 1e-2 lam_max, where Q_ss is the last single-stream reconstruction and Q_ms =
  d_lambda * rank. Total charge sum_i d_lambda = lam_max is checked exactly.

## 5. T2(i) protocol — multi-stream superposition in the same action

Engine `MultiStreamEngine` (subclass of fc.Engine): identical labels, ICs, dt rules,
split solver, monitors i except that SHELL_CROSSING is NOT a stop condition (crossings
are counted); the enclosing-charge build uses Q_tot = d_lambda * rank (sorted positions);
the acceleration is a(X_i) with a(x) from section 3; the potential energy is
-sum_i (1 + Q_tot(X_i))/X_i d_lambda (the gradient of which is exactly the acceleration
at fixed rank); F is integrated on the solver grid xg with trapezoid weights; the
boundary work uses the shells at min X and max X.

Stationarity argument to be stated in REPORT.md (derived by hand, tagged DERIVED-BY-HAND):
variation of C gives the unchanged split Euler equation (F minimised at fixed Q_tot);
variation of the shell positions gives the shell equation with the single-valued a(x).
Energy check: drift_rel = max|E - E(0)| / max(|E(0)|, 1) with the same work terms as
QW4_FORMATION section 7.

Runs: MS-R1 (R1 config, canonical) and MS-R2 (R2 config, alt), each run to
tau_end = 4 tau*_single with wall cap 300 s and the frozen step cap. Report: terminal
condition, tau, number of counted crossings, turn_info() (outermost shell + first + to -
velocity sign change), X range, J_min history (must stay >= 0 in the sense that
crossings are counted, not stops), split residuals, second-variation lambda_min at the
first post-crossing state (quadrature order 7, Dirichlet ends), and the V4-style
separation |X_turn - x_ta|/x_ta per footing.

## 6. T2(ii) protocol — conserved-fluid pressure channel

The QW4_CHART_DENSITY result is the anchor: for a conserved fluid with m = M/(A R^2),
the A-slot source is exactly 2K n R^2 p_b with p_b = m rho' - rho; dust (rho = c m)
gives p_b = 0 identically; a tangential layer stress gives -2K n R^2 sigma. Two
sub-channels are frozen and judged separately:

- **(ii-a) A-slot (metric-source) channel: candidate NO-GO family.** The claim to test
  is exact: the A-slot pressure source shifts the combination (Psi' - Phi') (the slip)
  and does not enter the shell acceleration a(x) = -(1+Q)/x^2 + W'(p(x)), which is
  sourced by the mass slot. Test by exact rational arithmetic on the record's own
  planted values (QW4_CHART_DENSITY K4: p_b1 = 7/4, K = 1, r = 1 adds +7/2 to
  E1 = 2r(Psi'-Phi') - Lam r^2) plus the symbolic statement d a / d p_b = 0 in the
  reduced force. If both hold, the family is excluded: NO pressure magnitude in this
  channel can move the fold (dominance: the fold is fixed by the Q-contrast, an
  independent sector).
- **(ii-b) Comoving-fluid force channel: continuation candidate.** Hypothesis H
  (flagged, assumed): the charge labels are comoving with the conserved fluid of the
  same action (the formation question's "charge flows with the matter"). Then the shell
  acceleration gains a_p = -c_s2 * d(ln rho)/dx, computed by central differences on
  the label grid from section 3. Frozen family: constant c_s2 in
  {0 (control), 1e-6, 1e-5, 1e-4, 1e-3}; admissibility cap c_s2 <= 1 (causality p_b <=
  rho). Protocol: switch on at tau_on = 0.8 tau*_frozen (declared), from the frozen
  ICs; bisect c_s2 in [1e-7, 1e-1] for the critical value c_s2_crit at which J_min stays
  > 0 through tau*_frozen + 1.0; then run at 10 c_s2_crit to tau*_frozen + 1.0 and
  report J_min, density peak, and whether any monitor fires. Sign control (P1): a
  uniform-density state must return a_p = +2 c_s2 / x > 0 exactly (outward pressure
  support), and a compressed state must return the opposite sign of the compression.

- **(ii-c) Relabeling channel: candidate NO-GO family.** The cheap fix (sort shells and
  reassign labels by rank at the crossing) is tested for its energy jump: at the
  crossing state, compute E_total before and after the rank reassignment with the SAME
  positions and velocities; if |dE|/max(|E|,1) > 1e-6, relabeling is not a symmetry of
  the action (the label is the conserved Noether charge) and the family is excluded.

## 7. T4 protocol — C6 and the split BVP

**(a) Frozen C6 reproduced exactly.** The frozen protocol of QW4_FORMATION run_c6 is
re-executed at N_lambda in {120, 240, 480} (n_x = 481, tau0 = 0.30 tau_c,
delta = 0.02 tau_c, 3 snapshots, central difference, wide grid and bulk grid). Its
published numbers (wide 3.508e-01 / 3.591e-01 / 3.566e-01; bulk 1.303e-02 / 1.025e-02 /
9.385e-03) are the reproduction target.

**(b) Temporal-sampling diagnosis.** For each N_lambda, report the number of adaptive
steps between the first and third snapshot, the dt at tau0, and the residual.

**(c) Controlled protocol (independent discretization #1: frozen spline + FD).** Force
dt = tau_c/2000 after every step, take 9 snapshots on a uniform tau grid over the same
window, compute Q_tau by a 4th-order (5-point) central difference and Q_x by the frozen
np.gradient; same wide and bulk grids. Report the ladder at 120/240/480/960 and the
factors per doubling.

**(d) Spectral protocol (independent discretization #2).** Fit lambda(X) and V(X) on the
material span by a Chebyshev least-squares series of degree min(24, N-1); evaluate Q and
V with the series; compute Q_x from the analytic derivative of the series. Same
snapshots as (c). Report the ladder and the per-doubling factors, plus the cross-
discretization agreement at the finest N.

**(e) Split BVP, two discretizations.** On the frozen C4 annulus (Q = 100 (x/x_ta)^3 on
[x_ta/25, x_ta], benchmark eta), solve the split at N_x in {121, 241, 481, 961} by
(i) the frozen FD Newton (fc.SplitSolver) and (ii) shooting: integrate the ODE from
x_in with C(x_in) = 0 and slope s (scipy solve_ivp, DOP853, rtol 1e-12, atol 1e-14),
solve C_x(x_out) = 0 for s by a secant iteration to 1e-13. Report: residual of each,
relative solution difference, the FD error against the shooting reference and its
convergence order, and the well-posedness determinant: two independent solutions of the
linearised homogeneous operator (u'' - 2u'/x - eta^2/(1-|p|)^2 u = 0) integrated from
x_in, and det [[u1(x_in), u2(x_in)], [u1'(x_out), u2'(x_out)]] (scaled). Nonzero
determinant on every tested grid = the linear BVP is uniquely solvable for every
source (well-posed); a zero determinant at any grid = operator/BC mismatch.

## 8. Frozen checks and thresholds (each prints measured value and threshold separately)

T1: C1 stop reproduction (7/7, |tau* - published|/published <= 1e-3, same condition and
contact pair); C2 Jacobian degeneration (J_min <= 1e-9 at the stop, 7/7, contact pair
(0,1) 7/7); C3 contact type (classification printed per run; the check passes if every
run classifies and the modal type is named); C4 approach law (alpha in (0,2], R^2 >=
0.9, 7/7); C5 field regularity (max|a| <= 0.05, blow-up ratio <= 2, one-sided jump
<= 1e-3 max|a|); C6 density exponent (beta <= 0.9); C7 resolution ladder (condition and
pair invariant at all four N, extrapolated tau*_inf finite, fit residual printed);
C8 charge continuity (<= 1e-2 lam_max; total charge exact).

T2(i): M1 multi-stream passes the stop (reaches tau >= tau*_single + 1.0, no breakdown,
split residual <= 1e-8, >= 1 counted crossing); M2 multi-stream energy (drift_rel
<= 1e-4); M3 outcome (terminal condition named; separation |X_turn - x_ta|/x_ta
computed per footing and compared with the 10% band); M4 stationarity (split residual
<= 1e-9 every step; lambda_min > 1e-6 at the first post-crossing state).

T2(ii): P1 pressure sign control (exact outward sign on a uniform state and the correct
sign under compression); P2 threshold (c_s2_crit bisected and printed, both footings);
P3 pressure continuation (at 10 c_s2_crit: reaches tau* + 1.0 with J_min > 0, no
crossing, finite density peak); P4 A-slot no-go (exact rational shift +7/2 and the
symbolic d a/d p_b = 0, both hold); P5 relabeling no-go (|dE|/max(|E|,1) > 1e-6).

T4: D1 C6 reproduction (all six published numbers to <= 1e-6 relative); D2 step count
printed per N (and <= 5 at N = 240, the frozen peak window; if more, the temporal
suspect is withdrawn); D3 controlled-protocol residual at 240 <= 0.1 x frozen value AND
factors >= 1.5 per doubling at 240/480/960; D4 cross-discretization agreement <= 20% at
the finest N (spline vs spectral); D5 well-posedness determinant nonzero on all four
grids (scaled |det| > 1e-6); D6 two-discretization BVP agreement (FD vs shooting <=
1e-6 relative at N_x = 961, FD order >= 1.8); D7 mechanical verdict (SAMPLING ARTIFACT
iff D3 and D5 and D6 pass; else OPEN with the named step).

Total scientific checks: 8 (T1) + 4 (M) + 5 (P) + 7 (D) = 24. Twins and controls are
reported separately (section 9) and never folded into the 24.

## 9. Twins and controls (each twin must FAIL on content; each control must PASS)

Five pairs, each a committed script under twins/ (twin, expected to fail) and
twins/controls/ (control, expected to pass); the runner records exit status and the
assertion that fired.

- T1: asserts the label-map Jacobian is nonzero at R1's stop (J_min > 1e-9) — must fail.
  Control: asserts J_min < 1e-9 and prints its value — must pass.
- T2: asserts the single-stream map stays injective at the stop (sorted order = label
  order) — must fail. Control: asserts the multivalued reconstruction Q_tot = d_lambda
  rank reproduces the enclosed charge and the total charge — must pass.
- T3: asserts the frozen C6 residual is temporally converged (frozen 3-snapshot estimate
  within 5% of the 9-snapshot fixed-dt estimate at N_lambda = 240) — must fail.
  Control: asserts they differ by more than 5% and prints both — must pass.
- T4: asserts the comoving-fluid pressure force vanishes identically at c_s2 = 1e-3 —
  must fail. Control: asserts the exact p_b = (Gamma-1) rho form and the nonzero force
  sign — must pass.
- T5: asserts the frozen split BVP is degenerate (BC-pairing determinant = 0) — must
  fail. Control: asserts det = 3 x_out^2 for the homogeneous pair {1, x^3} and
  det != 0 numerically — must pass.

A twin that passes means the criteria were wrong; that is stated in DEPARTURES.md and
the affected check is downgraded to NOT EVALUATED.

## 10. Words (frozen vocabulary and mechanical assembly)

Lane words per the brief: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) /
REFUTED / NOT EVALUATED / STATEMENT FALSE. Frozen outcomes: CONTINUATION EXISTS
(witness + numbers) / NO-GO (proof for a named family) / OPEN (exact step).

- T1 word, assembled: **CROSSING CHARACTERIZED (fold caustic of the Lagrangian map;
  field C^0; density divergence integrable)** iff C1..C8 pass; otherwise
  **CROSSING CHARACTERIZED MODULO <the failing item>** with the measured numbers.
- T2(i) word: **CONTINUATION EXISTS — MULTI-STREAM (witness + numbers)** iff M1, M2, M4
  pass; if M1 or M2 fails: **OPEN (multi-stream: <named failing item>)**.
- T2(ii) words: **PRESSURE CHANNEL CONTINUATION EXISTS (c_s2 >= c_s2_crit; numbers)**
  iff P1..P3 pass, reported per footing, never pooled; **NO-GO (scoped: A-slot pressure
  family)** iff P4 passes; **NO-GO (scoped: relabeling family)** iff P5 passes.
- T4 word: **C6 FAILURE IS A SAMPLING ARTIFACT — BVP WELL-POSED, NOT A DISCRETIZATION
  ERROR** iff D1, D3, D4, D5, D6 pass; otherwise **OPEN (<named failing item>)**.
- Overall word: concatenation of the four, with every number attached to its hypothesis
  set. Negative results are deliverables; nothing is tuned after the first run.

## 11. Environment, determinism, reproducibility

python 3.13.9 (miniconda base), numpy 1.26.4, scipy 1.14.1, darwin; no network; all
randomness absent (no random draws in this lane). The frozen QW4_FORMATION core is
imported read-only with bytecode writing disabled and its sha256 anchor printed before
and after each section. Rerun from the repo root:

    python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_crossing.py
    python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_continuations.py
    python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_c6_bvp.py
    python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_twins.py
    python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_assemble.py

each redirecting stdout to its .out capture with stderr suppressed (the committed .out
files are produced exactly that way). Section JSONs land in _scratch/ (untracked);
qw5_assemble.py merges them into QW5_FORMATION_CONT_results.json and prints the verdict.
Peak RSS and wall time are printed. Scratch stays in _scratch/ and is not committed.

## 12. G0b re-scoring obligations (parent out-of-band, 2026-12-12; reporting only)

Codex's wave-4 closeout (astra_63_push/WAVE4_CLOSE.md, commit a1c1173e52) names this lane
the G0b blocker and asks that any continuation be re-scored through the signed-delivery
accounting. Folded in before this freeze commit, as REPORTING obligations. No threshold
of sections 4-8 is moved and no check is added to the 24.

- Baseline to beat, read-only from qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX (REPORT.md
  section 3, ratio I_corr/Delta Q 0.9123-1.0068 in K4): **D_3 = 0.08570 canonical /
  0.07770 alt** against the frozen target 1 at the benchmark (log10 M_b = 10.75,
  z = 0.3). Footings separate, never pooled.
- This lane reports, per footing: (i) whether its continuations MOVE D_3, with the
  reason; (ii) a LOCAL signed-delivery ledger at the record surface x_ta for the
  multi-stream continuation: Q_s(tau) = d_lambda * #{X_i <= x_ta}, the outward and
  inward crossing counts, the velocity-flux sum across the surface, and the identity
  residual (the local divergence-theorem form of the G0b identity); (iii) the
  conservation result (M2) and the target check (M3 band, plus the baseline D_3 quoted
  as-is) on each footing.
- Nothing here is a new gate, a new threshold or a new adopted law; the numbers are
  descriptive and carry their hypothesis sets.

## 13. Deliverables and commit discipline

Deliverables: this file; REPORT.md; DEPARTURES.md; SOURCES.md; qw5_cont_core.py,
qw5_crossing.py, qw5_continuations.py, qw5_c6_bvp.py, qw5_twins.py, qw5_assemble.py;
their .out captures; twins/ + twins/controls/; QW5_FORMATION_CONT_results.json.
Pathspec-only git add of files this lane created; git diff --cached --name-status before
every commit; foreign staged entries unstaged (worktree untouched); .git/index.lock
polled in a bounded loop (3 s steps, up to 180 s), never deleted; on a commit timeout
check git log --oneline -3 -- <this folder> before retrying; no history rewrite; no
file deletion; no absolute repo path inside committed outputs; no record, closure,
astra_63_push or sibling-folder edit. Every deliverable file ends with the termination
line verbatim:

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
