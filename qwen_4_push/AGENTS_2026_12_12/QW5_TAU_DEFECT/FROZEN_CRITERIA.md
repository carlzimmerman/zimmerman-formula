# QW5_TAU_DEFECT — FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT`, wave 2026-12-12. Committed alone,
before any result script, number, or capture exists in this folder. Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled: canonical `a0 = 9.3603e-11 m/s^2` and alt `a0 = 1.1312e-10 m/s^2` are judged
separately in every test below.

## 1. The frozen question

QW5_FORMATION_TAU (`e930afd0f8`, criteria `8595b59060`) named one exact missing step:
the **inner-edge defect exponent** in

    tau_fold(node/cell; N) = tau* + A_def D^p_def,   D = 100/N,                   (Q)

with `p_def` **DERIVED, not fitted**. What is missing is a law for the fold-time shift
produced by the O(D) core charge that the node and cell label families place at the inner
boundary. This lane derives `p_def` from the fold structure at the inner edge and then
tests whether family independence of `tau*` follows, within the record's frozen 5%.

Not in scope: any gate word, G0b, D_3, 5.41, L*, kappa, the carrier, the mu ladder. This
lane measures one crossing time in the frozen dimensionless system and nothing else.

## 2. Frozen inputs (read-only)

- The ladder: the committed `QW5_FORMATION_TAU_results.json` / `qw5_tau_ladder.out`
  values, six rungs N = 120/240/480/960/1920/3840, three families (node, cell, edge),
  two footings, and the stored per-run audit arrays in
  `QW5_FORMATION_TAU/_scratch/runs/*.npz` (produced by the frozen `qw5_tau_core.py`,
  bit-exact to the frozen QW4 engine; the lane reads them, never rewrites them).
- The published edge limits (record, not re-derived here):
  canonical `T_edge = 210.1824 +- 0.2422`, L1 law `T + 2.4391 D^0.8050`, R^2 0.999581,
  Richardson 210.3106; alt `T_edge = 242.2951 +- 0.2792`, `T + 2.8112 D^0.8050`,
  R^2 0.999582, Richardson 242.4428.
- The published fold facts: the fold always occurs at the inner pair (0,1); J = dX/dlambda
  vanishes **linearly** in (tau_f - tau) with a finite closing rate (QW5_FORMATION_CONT
  T1(d): alpha = 1.000, R^2 = 1.000 over the pre-grind window); the density cusp at a
  non-degenerate quadratic fold has exponent -1/2 (QW5_CAUSTIC_TRANSPORT S4d/P5, slope
  -0.4973), the exact alternative candidate for `p_def`.
- Labels frozen in `qw5_tau_core.labels_of`: node `lambda_i = (i+1)D` (lambda_0 = D),
  cell `lambda_i = (i+1/2)D` (lambda_0 = D/2), edge `lambda_i = i*100/(N-1)`
  (lambda_0 = 0). Engine acceleration frozen: `a_i = -(1+lambda_i)/X_i^2 + W'(p_i)`, so
  the enclosed mass at the innermost shell is `1 + lambda_0`.

## 3. The defect, defined

At the inner material edge the continuum enclosed charge is `Q(inner) = 0` (plus the unit
baryon mass 1). The node and cell families instead place the innermost label at
`lambda_0 > 0`, and the engine counts that label as enclosed at its own position:
`1 + lambda_0`. The defect is therefore

    delta = lambda_0 :   node  D,   cell  D/2,   edge  0  (identically),             (D1)

an O(D) perturbation that vanishes identically only for the edge family. The innermost
shell is the one that never crosses (there is no material inside it); the fold is the
crossing of the pair (0,1), i.e. the second shell catching the first.

## 4. The derivation the lane must print (before any ladder test)

`p_def` must be obtained from two measured/deducible structural facts and printed as a
closed form:

- **(i) the order of the fold zero in time.** J_min(tau) = c (tau_f - tau)^alpha with
  alpha and c measured from the stored audit arrays over four decades of J. A linear zero
  (alpha = 1, finite c) means a defect of order delta shifts the fold time by
  `delta_tau = delta_J / c`, hence `p_def = 1` if delta_J = O(delta). A marginal zero
  (alpha = 1/2, or a caustic point moving as sqrt(tau_f - tau), or J ~ (lambda-lambda_c)^2
  with lambda_c -> 0) means `delta_tau ~ sqrt(delta_J)` and `p_def = 1/2`.
- **(ii) the order of the defect in delta.** delta_J at fixed tau must be proportional to
  lambda_0. Test: the matched-time ratio `delta_J(node)/delta_J(cell)` at
  `tau_q = 0.5 * tau_f,node`, where `delta_J(f) = J_disc,f(tau_q) - J_disc,edge(tau_q)`.

The derivation must also give the amplitude as a fold-geometry functional,

    A_def(family) = (1/c) * d J_disc / d lambda_0 |_(fold)                              (D2)

evaluated at the fold, with the chord part `J_{,lambda}(0,tau_f)` and the dynamical
(mass/field) part the integrated linear response of the Jacobi equation. The derivation is
printed in REPORT.md section 2 before any ladder-fit number.

## 5. Frozen test rules (fixed before any result)

All tests are per footing. `R_f(D) = tau_fold(edge; N) - tau_fold(f; N)` is the measured
defect response at fixed N (positive means the family folds earlier than edge).

- **R1 defect linearity (structure).** At every rung, at `tau_q = 0.5*tau_f,node`,
  `delta_J(node)/delta_J(cell)` must lie in `[2 - 0.10, 2 + 0.10]` (the derived ratio is
  `lambda_0,node/lambda_0,cell = 2`). PASS iff all six rungs on both footings are inside.
- **R2 exponent.** `p_loc = ln[R(1920)/R(3840)]/ln 2` per family per footing must lie in
  `[0.90, 1.10]` for the derived `p_def = 1` (the finest pair only; the finite-D response
  is not a pure power law and R2 is a local read, printed at every rung).
- **R3 limit and family independence.** With `p = p_def` FIXED (no free exponent), fit
  `tau_f = T_f + A_f D^p` by OLS to the **three finest rungs** (N = 960, 1920, 3840; two
  parameters). Family independence holds iff, on each footing separately,
  `|T_node - T_edge|/T_edge <= 0.05` **and** `|T_cell - T_edge|/T_edge <= 0.05`.
  Stability: leave-one-out over the three rungs must give a spread
  `max T - min T <= 0.10 * T_f` (the record's 10% LOO acceptance threshold).
  The two-finest-rung read is printed as a consistency line, not as the gate.
- **R4 discrimination.** The identical R3 procedure with `p = 1/2` (the CAUSTIC_TRANSPORT
  cusp candidate) must give a `T` **outside** 5% for at least one family on each footing.
  If the alternative passes R3 too, the ladder does not discriminate and the word is
  OPEN with that statement.
- **R5 universal amplitude (structure).** With `p = 1` and the amplitudes tied by the
  derived lambda_0 ratio (`A_node = A`, `A_cell = A/2`), a single two-parameter fit
  (T, A) to the six node+cell points at the three finest rungs must give
  `|T - T_edge|/T_edge <= 0.05` and a residual RMS `<= 0.20 * mean R` at the finest rung.
- **R6 all-rung diagnostic (not a gate).** The same fixed-p fit over all six rungs, and
  the per-rung residual of the finest-rung law, are printed. A residual larger than 20%
  of R at the finest rung is recorded as **finite-D non-asymptoticity** of the defect
  response (the defect amplitude at N = 120 is 83% of the baryon mass: not small), not as
  a failure of the derived exponent.

## 6. Words (frozen before the run)

- **P_DEF DERIVED + FAMILY INDEPENDENCE (numbers, tau* claimed)** iff the derivation of
  section 4 is printed and R1, R2, R3, R5 PASS and R4 PASS (the alternative fails).
  `tau*` is then claimed per footing as the edge-family limit with an uncertainty equal to
  the half-width of the full spread of {published L1 T_edge, the p=1 T_edge fit, T_node,
  T_cell, and the leave-one-out values of the three p=1 fits}.
- **P_DEF DERIVED BUT FAMILY INDEPENDENCE FAILS (numbers)** iff the derivation stands
  (R1 and R2 PASS, alpha = 1) but R3 FAILS.
- **OPEN (exact missing analysis)** iff R4 FAILS (no discrimination between p = 1 and
  p = 1/2), or the derivation cannot be closed (alpha not measurable, or R1 FAILS so the
  defect's order in lambda_0 is not established), or R5 FAILS while R3 passes (the
  amplitude tie cannot be made).
- Never: any word about the record's gates, G0b, D_3, 5.41 or L*. Never "PROVED" for a
  numerical extrapolation; the derivation is "DERIVED", the limits are "fitted limits with
  the frozen uncertainty".

## 7. Twins (each must FAIL on content) and controls (each must pass)

Twins are mutations of this lane's own claim; a twin that passes means the criteria were
wrong and is declared in DEPARTURES.md.

- **TW1 fitted exponent (the task's named twin).** Replace the derived `p_def` by a free
  two-parameter-plus-exponent fit over the finite ladder (the record's L1 route). Must NOT
  reproduce the family-independence verdict: it must fail R2 or R3, or return a `T` whose
  LOO spread exceeds 10%.
- **TW2 wrong edge assignment.** Assign the defect to the shell nearest the OUTER
  boundary (`lambda_max - lambda_last`: node 0, cell D/2, edge ~0) instead of the inner
  one. The derived ratio becomes 0:1 instead of 2:1; must fail R1.
- **TW3 total-charge assignment.** Attribute the defect to the family's total charge
  (edge carries `100*N/(N-1) > 100`, i.e. MORE than node) instead of lambda_0. This
  predicts `R_edge > R_node`; must fail on content against the measured sign.
- **TW4 marginal fold (the cusp candidate as a written claim).** Set alpha = 1/2 (a
  marginal zero) and hence `p_def = 1/2`; must fail R3 (this is the same arithmetic as R4,
  declared as the twin form of the alternative).
- **C1 ladder reproduction.** The six-rung table and the edge L1 limit
  `210.1824 +- 0.2422`, `A = 2.4391`, `p = 0.8050`, R^2 = 0.999581 must reproduce from the
  stored ladder by the predecessor's fit rule, exactly to the published digits.
- **C2 alpha reproduction.** alpha = 1.000 (to the published statement) must reproduce on
  the node family at N = 240 and hold on all 12 (family x rung) stored cells.
- **C3 chord identity.** On the analytic initial map
  `X(lambda) = (a^3 + (R0^3 - a^3) lambda/100)^(1/3)`, the first-cell chord slope must
  equal `J` at the cell midpoint to `<= 1e-12` relative for all three families (an exact
  polynomial identity, machine-precision check).
- **C4 matched-time control.** `delta_J(edge) = 0` identically and
  `delta_J(cell)/delta_J(node) = 0.5` to the same digits as R1's ratio (the control for
  R1's arithmetic).
- **C5 independent N = 7680 check.** The stored `edge_N7680` STEPCAP run's own linear
  J_min extrapolation (published 210.2504, not a fit point) must agree with the p=1
  edge extrapolation from the six-rung ladder to `<= 1e-3` relative. This is an
  independent check of the exponent p = 1 for the family whose defect vanishes.

Any twin that passes, any control that fails: declared in DEPARTURES.md and the criterion
in question is not used to move the word.

## 8. Honesty rules

- Every number printed with its source file and the exact hypothesis set; every number
  produced by a rerunnable script under `python3 -B`; no network; no fabricated number.
- No absolute repo paths in committed outputs (repo-relative only).
- The stored ladder is read-only. If a single check rung is run it is declared, cheap,
  and never enters a fit; the frozen route uses the stored ladder only.
- The not-derived part (the finite-D response function F(D) beyond its leading power) is
  named in REPORT.md as the residual; it is not used to move the word.
- Footings never pooled: every test is printed canonical and alt separately, and no
  number is averaged across footings.
- `_scratch/` stays untracked. Twins and controls live in `twins/` and `twins/controls/`
  and write their own captures.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
