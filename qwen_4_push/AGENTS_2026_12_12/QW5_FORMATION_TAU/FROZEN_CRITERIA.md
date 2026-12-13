# QW5_FORMATION_TAU — FROZEN CRITERIA (committed alone, first)

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU, wave 2026-12-12. Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings
never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, judged
separately at every step and at every fit. P14 and P16 are postulates pending screen
selection.

This file is committed ALONE, before any script, number, JSON, capture, twin or build
output exists in this folder, per qwen_4_push/AGENTS_2026_12_11/BRIEF.md (every rule
applies in full, with this wave's termination line).

## 1. The frozen question

QW5_FORMATION_CONT (commits c6fb782dd6 criteria, f63dc6b0f7 result) established that the
QW4_FORMATION SHELL_CROSSING stop is a fold of the charge-label map at the inner material
edge pair (0,1), and that **tau* is not a converged physical quantity**: 119.4841 /
134.4199 / 154.5380 / 174.3835 / 189.4243 at N_lambda = 120/240/480/960/1920, best fit a
DIVERGING power law tau* = 116.571 d_lambda^(-0.1705) (R2 0.9934), and a legitimate
cell-centred relabeling of the same inner edge moves tau* by 21% at fixed N. That lane's
named open step 1 is this lane's whole task: **a fold-tracking continuum measure (zero of
min_lambda J) with a label-convention-independent inner boundary**, and the continuum limit
of the crossing time.

Frozen outcome of this lane, exactly one of:

- **TAU* SCIENTIFIC** — a converged value with its convergence law and uncertainty,
  reported separately for the canonical and the alt footing; or
- **OPEN (exact missing step)** — the step that would make tau* scientific, named exactly,
  with the numbers that block it and the strongest statement the numbers do support.

Nothing in this lane changes a gate word, adopts anything, or measures G0b.

## 2. The frozen system (unchanged; only the measure and the inner boundary are new)

Dimensionless local system exactly as QW4_FORMATION FROZEN_CRITERIA section 2 and
QW5_FORMATION_CONT FROZEN_CRITERIA section 2 (astra_63_push/THEORY.md, MOVING_CRITERIA H3):

- x = r/r_M, r_M^2 = G M / a0; tau = t sqrt(a0/r_M); eta = mu r_M; T = 1 + Q; lambda = Q.
- p = (Q - C)/x^2, |p| < 1; W(p) = -|p| - log(1-|p|); W'(p) = p/(1-|p|).
- F[C,Q] = int [ (C_x)^2/(2 eta^2 x^2) + x^2 W(p) ] dx; Euler equation
  C_xx - 2 C_x/x = -eta^2 (Q-C)/(1-|p|); BC1 C(x_in) = 0, BC2 C_x(x_out) = 0
  (adopted closures; QW4_FORMATION D1).
- Single-stream shell equation X_tautau = -(1 + lambda)/X^2 + W'(p(X)); lambda is the
  enclosed charge at that shell; (1 + lambda) is the total enclosed charge including the
  record's central unit.
- Phantom counted ONCE; kappa = 1/2; 5.41 and L* FITTED; nothing here derives them.

Benchmark geometry (record-pinned, loaded at runtime through the record's own loader
rgk1_layout_eval.py at LMG = 10.75, ZG = 0.3, variant c; record inequalities x >= 112 and
mu R >= 200 asserted before use): canonical x_ta = 112.12474168671008, eta =
1.812078878865951; alt x_ta = 123.272717, eta = 1.648361. No new constant enters.

Frozen engine: qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/formation_core.py imported
READ-ONLY (sys.dont_write_bytecode = True, path insert, sha256 printed before and after
every section; anchor A0 must be unchanged). The lane's own classes SUBCLASS fc.Engine and
re-implement ONLY the label array in reset(); the frozen SplitSolver, monitors, dt rules,
step cap and tolerances are reused unchanged. The acceleration path is the frozen one.

## 3. The frozen definition of tau* (this section is the whole point of the lane)

**D1 (label map).** At time tau, shell i (i = 0..N-1) carries label lambda_i and sits at
X_i. The piecewise-linear charge-label map is X: lambda -> X through the points
(lambda_i, X_i). The Jacobian on the label cell [lambda_i, lambda_{i+1}] is

    J_i = (X_{i+1} - X_i) / (lambda_{i+1} - lambda_i),      J_min = min_i J_i.

J_i > 0 for all i means the map is injective (no shell crossing). **The fold condition is
J_min = 0**; the FIRST time it is attained along the flow is the fold time. This is the
density divergence condition: the matter density is proportional to 1/(x^2 J), so J -> 0
is a caustic.

**D2 (the three relabeling families).** The physical content of the discrete reduction is
the map lambda -> X, not the choice of the N labels at which it is sampled. Three families
are frozen, all with lambda_max = 100 exactly and all sampling the SAME initial condition
X(lambda,0) = (a^3 + (R0^3 - a^3) lambda/lambda_max)^(1/3), a = R0/2:

- **node** (the record's own): lambda_i = (i+1) D, D = 100/N. Innermost label D.
  This is the family of QW4_FORMATION and QW5_FORMATION_CONT; it assigns the innermost
  shell's own charge D as already enclosed at its own position (a half-cell error).
- **cell** (the predecessor's diagnostic): lambda_i = (i+1/2) D, D = 100/N. Innermost
  label D/2. The consistent placement for a shell that represents a finite-thickness cell.
- **edge** (NEW here; the continuum inner boundary): lambda_i = i D, D = 100/(N-1),
  i = 0..N-1. Innermost label **exactly 0**, outermost exactly 100. The innermost point is
  the free surface of the hollow core and carries no shell charge; the enclosed charge at
  it is 0, exactly as in the continuum initial condition Q(inner edge) = 0. This family
  removes the O(D) central-charge defect that drives the near-marginal inner pair in the
  node and cell families (QW5_FORMATION_CONT section 1(g): the innermost shell's enclosed
  charge is 1 + D).

**D3 (the fold time).** For a family and resolution N, run the frozen engine to its first
stop and locate the FIRST downward zero of J_min along the flow: bracket it between the
last step with J_min > 0 and the first step with J_min <= 0 (the frozen SHELL_CROSSING
monitor fires on the first non-positive position difference), and linear-interpolate
J_min(tau) between those two steps. That interpolant zero is tau_fold(N; family). The raw
stop time is reported too (it is the reproduction target of G0). J_min is linear in
tau* - tau at the fold (QW5_FORMATION_CONT C4: alpha = 1.000, R2 = 1.000), so the
interpolation is consistent, not cosmetic.

**D4 (the definition of tau*).** tau* is the CONTINUUM FOLD TIME

    tau* = lim_{D -> 0} tau_fold(N; family),      D = 100/N,

required to exist and to be **independent of the family** (node, cell, edge). It is
convention-free in the following precise sense, and this is the claim the lane tests, not
assumes: (i) J_min = 0 is a zero of the derivative of the material map, i.e. a caustic of
the matter flow, not a property of any label grid; (ii) the continuum inner boundary is
Q(inner edge) = 0, which the edge family realises exactly and the node/cell families
realise only to O(D); (iii) if the three families' limits agree, the residual finite-D
dependence is a discretization error, not a convention, and the limit is a property of the
continuum system alone. If the limits do not agree, the label-map fold time is
convention-dependent and tau* is not defined by this route — that is a possible, and
honest, frozen outcome (OPEN).

**D5 (the direct derivative test, primary physical diagnostic).** At fixed tau (before the
earliest fold), the inner-edge Jacobian J_edge(tau) is the derivative at lambda = 0 of a
least-squares cubic in lambda through the first min(6, N) shells; for the edge family the
inner shell is at lambda = 0 and the cubic is a genuine interpolant (no extrapolation
beyond D). J_edge(tau) is reported for every family and every N at tau in
{40, 80, 120, 160} (all four lie before the earliest measured fold on both footings). The
sequence J_edge(tau; N) is the direct test of whether the continuum derivative exists and
whether it ever vanishes: if J_edge converges to a positive function of tau on the tested
window, the discrete fold is created by the finite-D inner boundary and no continuum
caustic exists on that window; if it converges to a function that crosses zero, the caustic
is continuum and its zero is tau*.

## 4. The frozen ladder and the frozen extrapolation laws

**Ladder.** N in {120, 240, 480, 960, 1920, 3840}, each of the three families, each
footing separately (36 runs). N = 7680 is run additionally on the canonical footing for
the **edge** family only, as a one-point consistency check that is NOT used in any
primary fit (a fit point must exist for all three families). N_x = 481 frozen; the N_x
control is G3. Step cap 200000, wall cap 600 s, frozen dt rules; every run must stop at
SHELL_CROSSING (G2).

**Extrapolation laws** (least squares over the six ladder points of each family/footing;
D = 100/N; all fits reported with their R^2 in tau-space):

- **L1 (finite power law, PRIMARY)**: tau_fold(N) = T + A D^p, p free, fitted by
  nonlinear least squares with p bounded to [-3, 3]; the reported value is T.
- **L2 (Richardson, first order)**: tau_fold(N) = T + A D.
- **L3 (divergent power law)**: log tau_fold = log A - p log D (the
  QW5_FORMATION_CONT law); this law has NO finite limit; p > 0 is a divergence.
- **L4 (marginally finite)**: tau_fold(N) = T + A D ln(1/D).

**Frozen acceptance rule for a finite limit** (all four, per footing, per family):
(a) L1 gives p > 0; (b) L1 R^2 >= 0.99; (c) L1 is stable: refitting with any ONE ladder
point dropped changes T by <= 10% (leave-one-out, 6 refits); (d) L2's T agrees with L1's T
to within 25%. Only then is T quoted as the family's limit.

**Frozen convention-agreement rule.** The convention dependence is CURED only if the three
families' accepted limits agree pairwise, max/min <= 1.05. If one family has no accepted
limit, the cure is not established; the families that do are reported and the disagreement
is a number, not a waiver.

**Uncertainty (frozen).** Per footing, sigma = the half-width of the full spread of
{T_L1, T_L2, the six leave-one-out T's, the three families' T's, and the two N_x control
values of G3} about the accepted central value; quoted with the value as tau* +- sigma.
If the spread exceeds 10% of the central value, the value is reported with that spread and
the word cannot be TAU* SCIENTIFIC.

## 5. The frozen gates, controls and twins

- **G0 (instrument reproduction).** The node family, canonical footing, N = 120/240/480/
  960/1920 must reproduce QW5_FORMATION_CONT's five published values 119.4841 / 134.4199 /
  154.5380 / 174.3835 / 189.4243 to relative deviation <= 1e-6 (raw stop times; the lane's
  engine is the frozen engine with only the label array re-implemented).
- **G1 (the fold is a fold).** In every run: the stop condition is SHELL_CROSSING; the
  bracketing J_min values straddle zero; report argmin_i pair, contact radius and J_min
  before/after. The tracked zero is the FIRST one: no earlier step may have J_min <= 0.
- **G2 (no foreign stop).** Every run used in a fit stops at SHELL_CROSSING (a run that
  stops at CENTRAL_FOCUSING / ADMISSIBILITY_LOST / SATURATION / NUMERIC_BREAKDOWN is
  reported and excluded from the fit, with the exclusion counted; if any run is excluded,
  the word is scoped to the runs that remain).
- **G3 (field-resolution control).** Edge family, canonical, N = 960, N_x in {481, 961}:
  |tau_fold(961) - tau_fold(481)| / tau_fold(481) <= 5%. Both values enter sigma. The same
  pair is run for the alt footing. (The frozen FD field solver is under-resolved at the
  outer edge by 2.1e-3 relative at N_x = 961, QW5_FORMATION_CONT T4(f); this gate measures
  whether the fold time cares.)
- **G4 (fixed-time derivative convergence).** D5's J_edge(tau; N) table is printed; the
  relative change from N=1920 to N=3840 must be <= the change from N=960 to N=1920
  (monotone convergence of the derivative, factor <= 1). A failure is reported as a
  measured FAIL, not a waiver; it does not by itself change the word but is quoted in it.
- **G5 (twins and controls).** Each twin in twins/ must FAIL on content; each control in
  twins/controls/ must compile/pass. A twin that passes means the criteria were wrong: it
  is reported in DEPARTURES.md and the word is downgraded to OPEN.

**Twins (frozen; each must fail on content):**

- **T1 edge-boundary masquerade**: rerun the edge family with the innermost label reset to
  D (the record's O(D) core charge) and feed the result to the convention-agreement rule;
  the rule must reject the pair (the two "edge" values must disagree by more than 5%), else
  the inner boundary is doing nothing and the criteria are wrong.
- **T2 finite-limit masquerade**: fit the DIVERGENT node-family sequence with L1 and claim
  its T; the acceptance rule must reject it (p <= 0 or R^2 < 0.99 or leave-one-out
  instability) — if it accepts, the criteria fail.
- **T3 fold-sign flip**: replace J_i by -J_i (track the expansion of the map instead of
  its compression) so the monitor looks for a zero of max_i(-J_i) = -J_min; it must find
  no crossing at the true fold time, and the G1 bracket (J_min before/after) must fail to
  straddle zero in the correct direction.
- **T4 two-point masquerade**: treat the cell family's N=240 and N=960 values as the
  converged limit (their mean) and apply the convention-agreement rule to node vs that
  limit; the rule must reject (spread > 5%).

**Controls (frozen; each must compile/pass):**

- **C1 analytic fold tracker**: the exact map X(lambda,tau) = X0(lambda)(1 - tau/tau_f)
  has J = J0 (1 - tau/tau_f) and its fold at tau_f exactly, for every N and every family;
  the tracker must return tau_f to <= 1e-12 relative and identically across the three
  families (this is the control that the tracker itself is convention-free).
- **C2 frozen-stop reproduction**: the frozen 7-run config table at N = 240 must reproduce
  R1..R7's published tau* (7/7, rel <= 1e-3), the QW5_FORMATION_CONT C1 target.
- **C3 quadratic-map derivative**: X(lambda) = a + b lambda + c lambda^2 with b, c given;
  J_edge from D5's cubic fit must return b to <= 1e-10 relative on all three families at
  N = 480.
- **C4 code-unit control**: the lane's engine with the node family and no other change must
  be bit-identical to the frozen fc.Engine on one production step sequence (max abs
  difference of X, V over 200 steps = 0).

## 6. The frozen words

- **TAU* SCIENTIFIC** — iff, on BOTH footings separately: a finite limit is accepted for
  the edge family by the section-4 rule; the three families' accepted limits agree within
  5%; G0-G3 pass; G5's twins all fail and controls all pass. The value is quoted with its
  law (L1 exponent p and R^2, the L3 exponent for the record's family), its uncertainty
  from section 4, and its convergence law.
- **OPEN (exact missing step)** — otherwise. The report names the exact step and prints the
  numbers that block it. Sub-claims carry the lane words: PROVED (scope) /
  PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE.
- **REFUTED** for "tau* is a converged physical quantity under the record's node-centred
  labels" if the node-family sequence is divergent under L1/L3 as frozen here.
- A negative result is a deliverable. No number is written without its rerunnable script;
  every number is printed with the file that produced it and the hypothesis set it depends
  on. Footings are never pooled.

## 7. Fixed hypotheses attached to every number

Benchmark mu = 198/Mpc (MKV1 CONDITIONAL), RGK1 LMG = 10.75, ZG = 0.3, variant c, family
E1 (the QW4_FORMATION R1 config), lam_max = 100, BC1/BC2 closures, velocity-Verlet with
the frozen dt rules, N_x = 481 unless G3, no random draws (none used), no network, python
3.13.x, numpy/scipy versions printed. The alt footing differs only through eta, x_ta and
a0. Nothing here is a statement about G0b, D_3, 5.41, L* or any gate word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
