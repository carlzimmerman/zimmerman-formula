# QW5_CARRIER_STATIONARY · FROZEN CRITERIA (committed alone, before any script, number, Lean file, result JSON or build output exists in this folder)

Carl's decision context (2026-12-12). WAVE5_STATUS.md's open list names **global stationarity of `F[C,Q]`**;
QW5_INNER_MATCH (REPORT §10 item 3) says of its own full member: *"The member solves the local system on each
piece and is stationary under variations vanishing at the origin and `3.5 x_ta`, but it is NOT claimed as the
global minimiser of `F[C,Q]` on the full interval (the inner carrier's homogeneous `u^3` amplitude is fixed by
matching, not by a natural boundary condition at the origin)."* This lane freezes that exact question.

**Frozen question.** The record's own variational principle (astra_63_push/THEORY.md, "How to generate a
candidate without fitting the split") is

    F[C,Q] = ∫ [ (∂ₓC)²/(2η²x²) + x² W((Q-C)/x²) ] dx,      W(p) = -|p| - log(1-|p|),
    W′(p) = p/(1-|p|),   W″(p) = 1/(1-|p|)²,   |p| < 1,

minimised over `C` at **fixed `Q(x)`** with **matching boundary values on a finite annulus**. Is the FULL carrier
member of QW5_INNER_MATCH (one member `0 -> 3.5 x_ta` per cell, `C` = the degree-7 central carrier on
`[0, 0.20 x_ta]` joined to the record's annulus carrier on `[0.20 x_ta, 3.5 x_ta]`, `Q` = the carrier-first
inverse below the join and the record's fitted charge above it) a **genuine stationary configuration of that
principle** — Euler-Lagrange residuals vanishing on both interior pieces, no distributional delta at the join,
and both endpoint boundary slots stated — or is there an **exact residual obligation**?

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled:
canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately everywhere. No network. No
fabricated numbers; an honest FAIL is a deliverable.

## Scope (frozen)

IN: (1) the record's first variation stated exactly, every slot (C, C_x, Q, η, explicit x), boundary terms kept,
as sympy literal zeros; (2) reconstruction of the full member from the read-only inputs by the frozen
QW5_INNER_MATCH algorithm, with a control that it reproduces the stored member; (3) pointwise
Euler-Lagrange residuals of the member on `(0, u_m)` and `(u_m, 3.5 x_ta)` with convergence; (4) the
distributional residual at `u_m` (flux jump, `Q_u` jump, residual jump); (5) the boundary slots at both ends,
the Dirichlet vs natural fork, and which of the two the record requires; (6) the second variation (strict
positivity, exact; numerical Rayleigh gap as a diagnostic); (7) the `Q` slot (`∂F/∂Q = W′(p)`) reported, since
the record holds `Q` fixed; (8) weak-form stationarity in quadrature with convergence; (9) twins/controls;
(10) a Lean closed-form layer.

OUT (named, not attempted): any global minimisation **over Q** (the record fixes `Q`; THEORY.md: "Strict
convexity at fixed Q says nothing about the stability of Q itself"); the `mu` ladder below the MKV1 benchmark;
the full moving solution or any time evolution; formation history; any change to the six fitted scores (they
stay controls); the record's annulus member or any record file; any gate word; any adoption.

## Read-only inputs (pins resolved in SOURCES.md at run time)

- qwen_4_push/AGENTS_2026_12_11/BRIEF.md; qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md.
- astra_63_push/THEORY.md: the `F[C,Q]` split, `W`, `W′`, `W″`, the fixed-`Q` Dirichlet statement, the second
  variation, the "smooth interior fields with one-sided limits at the edges" scope, and the sentence that strict
  convexity at fixed `Q` says nothing about `Q` itself.
- qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/ in full: REPORT.md, FROZEN_CRITERIA.md, the five scripts, the
  four captures, the two results JSONs. The member, its stored numbers, its join data and its open item 3.
- qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/ in full: the `F[C,Q]` split and the carrier-first
  equations, the annulus member's `C = 0` at both faces, "the unique stationary point of `F[C,Q]`".
- qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/ in full: the carrier-first convention and the held-equation
  audit machinery (read for convention only; no held claim is made here).
- astra_63_push/compensated_results.json, compensated.json, population.py, response.py (the record's charge and
  shell layout; only the charge/shell tables are used, no re-implementation of any survey).
- closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/{rgk1_layout_eval.py,rgk1_layout.npz} (the committed node
  machinery, run unchanged).

## Units and definitions (frozen, the record's own; same as QW5_INNER_MATCH)

Masses in M_b (point-baryon units), radii in r_M = sqrt(G M_b / a0), u = r/r_M, x_ta = r_ta/r_M, `U = 3.5 x_ta`
(the record's matched-donor outer edge), `u_m = 0.20 x_ta` (the record's first shell outer edge), `u_1 = 0.12
x_ta`. `T = 1 + Q`; `Q` = enclosed clock charge; `C` = enclosed carrier; `p = (Q-C)/u² = KP_r/a0`;
`rho = C_u/(4 pi u²)`; `eta = mu r_M`; `a_c/a0 = p/(1-|p|) - T/u²`.

**The record's functional and its slots (frozen; re-derived in this lane as sympy literal zeros).** With
`L(u, C, C_u; Q, eta) = C_u²/(2 eta² u²) + u² W(p)`, `p = (Q-C)/u²`:

    (V1)  ∂L/∂C_u = C_u/(eta² u²)                       [flux slot]
    (V2)  ∂L/∂C   = -W′(p) = -p/(1-|p|)                 [bulk slot]
    (V3)  ∂L/∂Q   = +W′(p) = +p/(1-|p|)                 [data slot; the record HOLDS Q fixed]
    (V4)  ∂L/∂u|_expl = -C_u²/(eta² u³) + 2u W(p) - 2(Q-C)W′(p)/u    [explicit-coordinate slot]
    (V5)  ∂L/∂eta = -C_u²/(eta³ u²)                     [stiffness slot; the record holds eta fixed]

    (V6)  δF[k] = ∫_a^b [ -(C_u/(eta² u²))_u - W′(p) ] k du + [ C_u k/(eta² u²) ]_a^b     (δQ = 0, δeta = 0)

    (V7)  bulk EL:  (C_u/(eta² u²))_u = -W′(p)   <=>   C_uu - 2C_u/u = -eta²(Q-C)/(1-|p|)   [(N4)/(N5)]

    (V8)  second variation, fixed Q and fixed endpoints:
          d²F[k] = ∫_a^b [ k_u²/(eta² u²) + W″(p) k²/u² ] du,   W″ = 1/(1-|p|)² > 0

**The member (frozen, exactly QW5_INNER_MATCH's construction; no parameter fitted here).** Per cell
(variant c/m/p x footing canonical/alt, MKV1 `mu = 198/Mpc`, log10 M_b = 10.75, z = 0.3):

- `[0, u_m]`: the degree-7 carrier `C(u) = sum_{k=0..7} c_k u^k` with `c_2 = c_4 = 0`, the eight frozen
  coefficients; `Q(u) = C + u² p` with `p = B/(u²+|B|)`, `B = (2C_u/u - C_uu)/eta²` (the carrier-first inverse;
  the inner charge is a DATA INPUT the record does not supply below `0.12 x_ta`, not a fitted parameter).
- `[u_m, U]`: the record's annulus carrier `C_ann`, the collocation solution of (V7) on `[0.12 x_ta, 3.5 x_ta]`
  with `C = 0` at both faces and `Q = Q_rec` (the record's fitted charge: `M3` + the committed compensated shell
  table at 10.75, minus the matched debit uniform in volume between 1 and 3.5 `x_ta`).
- `C`, `C_u`, `C_uu` continuous at `u_m`; `Q` continuous at `u_m`; `Q_u` jumps there (the record's own
  charge-density jump at a shell edge).

**Residuals (frozen definitions).**

    (R4)  R4(u) = C_uu - 2C_u/u + eta²(Q-C)/(1-|p|)          [the record's own (N4) form]
    (R5)  R5(u) = (C_u/(eta²u²))_u + W′(p) = R4(u)/(eta²u²)  [the flux form; identical zero set for u > 0]
    (W)   δF[phi] = ∫_0^U [ C_u phi_u/(eta²u²) - W′(p) phi ] du   [weak form; needs only C_u]
    (A)   A[phi]  = ∫_0^U [ |C_u phi_u|/(eta²u²) + |W′(p) phi| ] du   [the same integral with absolute values]

## Checks, thresholds and failure rules (measured value and threshold printed separately; frozen order)

- **S0 derivation (sympy).** Literal zeros for: (V1)-(V5) (every slot); (V6) as an antiderivative identity
  (`L_C k + L_{C_u} k_u = [L_{C_u} k]_u + (L_C - (L_{C_u})_u) k`); (V7) both directions; (V8) against the
  record's printed `∫[(∂ₓk)²/η² + W″k²]dx/x²`; the carrier-first inversion `u²p/(1-|p|) = B` on both `|B|`
  branches (with `p = B/(u²+|B|)`); the origin flux `C_u/u² -> 3c_3` for the member's polynomial; and the join
  identities (flux-continuity kills the join slot; a jump in `Q_u` contributes no delta because `W′(p)` depends
  on `Q`, not `Q_u`). Any identity failing as a literal zero => **STATEMENT FALSE** for this reduction; the lane
  reports it and changes no threshold.
- **S1 member reconstruction control.** The member rebuilt in this lane from the read-only inputs reproduces the
  stored QW5_INNER_MATCH values: `C(0.8 x_ta)`, `C(x_ta)` and `C(3.5 x_ta)` to relative <= 1e-9; the stored eight
  inner coefficients `c_k` to |Δ| <= 1e-9 max(1,|c|); `Q(u_m)` to <= 1e-9 max(1,Q). A control FAIL aborts the
  lane (no downstream number is reported).
- **S2 inner bulk residual.** On `[1e-6 u_m, u_m]`, 2001 equally spaced nodes, `max |R4| <= 1e-9`. (Threshold
  provenance: the inner pair is a polynomial of exact degree 7 and the inverse is an exact algebraic identity,
  so `R4` is zero in exact arithmetic; QW5_INNER_MATCH reports `max|R4| = 1.1e-14` at 200 nodes. 1e-9 is 5
  orders above that and 7 orders below the O(10-100) size of the terms.) FAIL => member not stationary on the
  inner piece.
- **S3 annulus bulk residual.** On `(u_m, U)`:
  (a) at the member's own collocation nodes, `max |R4| <= 1e-8` (provenance: the solver tolerance is 1e-10 and
  QW5_INNER_MATCH C1 reports `rms residual = 1.0e-10`; 1e-8 allows a 100x margin);
  (b) on a 40001-node dense grid (which includes the collocation nodes) the measured `max |R4|` is REPORTED for
  four solve refinements (n0 = 1500, 3000, 6000, 12000) and must **not increase** overall — the between-node
  value is the cubic interpolant's own representation error, not a member defect, and it must fall under
  refinement;
  (c) an independently tightened solve (n0 = 6000, tol = 1e-12) must reproduce the stored `C(0.8 x_ta)`, `C(x_ta)`
  to relative <= 1e-4 (a bound on the member's own accuracy; the measured value is reported).
  FAIL of (a) => member not stationary on the annulus; FAIL of (b) or (c) => the member's stored representation
  does not support the residual claim and the lane reports the measured numbers as an OPEN step.
- **S4 join (distributional residual at `u_m`).** `|[C]| <= 1e-9 max(1,C_max)`; `|[C_u]| <= 1e-8 (1+|[C_u]|)`;
  `|[C_uu]| <= 1e-6 (1+|[C_uu]|)`; `|[Q]| <= 1e-9 max(1,Q)`; the delta coefficient
  `D_m = |[C_u]|/(eta² u_m²) <= 1e-8`; `|[R4]| <= 1e-6`. `|[Q_u]|` and `|[W′(p)]|` are REPORTED and must be
  finite (`|[W′(p)]| <= 1e-2`): a bounded jump in `W′(p)` contributes no delta. PASS of all five gates =>
  no distributional delta at the join.
- **S5 boundary slots at both ends.** (a) Dirichlet satisfied: `|C(0)| <= 1e-12` and
  `|C(U)| <= 1e-9 max(1,C_max)`. (b) The two slot coefficients are REPORTED with their values:
  `B_0 = -C_u(0+)/(eta² 0+²)` evaluated as the finite limit `3 c_3/eta²`, and `B_U = +C_u(U)/(eta² U²)`.
  (c) The natural conditions are `C_u(0+) = 0` (i.e. `c_3 = 0`, zero central density) and `C_u(U) = 0`; the
  member's distances from them are REPORTED (both nonzero). (d) The record's requirement is read from
  THEORY.md's own words, "minimize over C with matching boundary values on a finite annulus": **Dirichlet at
  both ends**. Gate: (a) PASS and (c) printed with both defects nonzero. PASS => the member satisfies the
  record's boundary requirement and both slots vanish for every admissible variation
  (`phi(0) = phi(U) = 0`); the natural reading is NOT the record's and would cost the printed defects.
- **S6 second variation.** (a) `|p| <= 1 - 1e-9` at every node on `[0, U]` (so `W″` is finite and positive);
  (b) the numerical Rayleigh quotient `lambda1 = min Q[k]/N[k]` over the Dirichlet class
  (`Q[k] = ∫[k_u²/eta² + W″(p)k²]du/u²`, `N[k] = ∫k² du/u²`, `k(0) = k(U) = 0`), computed by a finite-element
  Galerkin discretisation on three meshes, must satisfy `lambda1 >= 0.99` on every mesh with a relative drift
  `<= 5e-2` between the last two. (Exact bound: `W″ >= 1`, so `lambda1 >= 1` analytically; the gate is a check,
  not the proof. The exact statement is the Lean theorem.) FAIL => the strict-convexity claim does not hold.
- **S7 the Q slot.** `max |W′(p)| = max |p|/(1-|p|)` over `[0, U]` is REPORTED; the gate is
  `max|W′(p)| > 1e-9`, i.e. the member is **not** stationary under a variation of `Q`. This is a scoped finding,
  not a failure: the record holds `Q(x)` fixed (THEORY.md), so the `Q` slot is data, not a variational field.
  A member with `p = 0` everywhere would be stationary in `Q` too; the member is not one.
- **S8 weak form (quadrature with convergence).** Twelve Dirichlet test functions `phi` (four global polynomial
  bumps `((u-a)/(b-a))^m (1-(u-a)/(b-a))^n`, four `C^inf` compact-support bumps away from both ends, four
  piecewise-polynomial bump functions), all with `phi(0) = phi(U) = 0`. `deltaF[phi]` and `A[phi]` are computed
  with composite Gauss-Legendre quadrature on the same element decomposition (breakpoints at every record shell
  edge), at 5, 10 and 20 nodes per element; the quadrature sequence must agree to relative <= 1e-9 between
  10 and 20 nodes (convergence of the quadrature itself). Gate: `|deltaF[phi]| / A[phi] <= 1e-5` for every
  test function at the reference member, and the same ratio at the tightened solve (n0 = 6000, tol = 1e-12) must
  be `<=` the reference value (the defect is not a discretisation artifact that grows under refinement). FAIL =>
  exact residual obligation (the value is printed).
- **S9 twins/controls.** Five numeric twins, each must FAIL on content (the frozen check it attacks fires and
  rejects it, with the firing quantity printed); three numeric controls must PASS. Four Lean twins, each must
  FAIL to compile; four Lean controls (the same file with the mutation undone) must COMPILE. A twin that passes
  => these criteria were wrong; DEPARTURES.md and a prominent report.
- **S10 hygiene.** No absolute repo paths in committed files; every `.md`/`.out`/`.py` deliverable ends with the
  wave termination line; `_scratch/` is untracked and not committed; the Lean build runs from source into an
  empty folder OUTSIDE the repository with the record lake build folder off `LEAN_PATH`.

## Words (frozen)

Per-check PASS/FAIL with measured value and threshold separate. Lane words, exactly: PROVED (scope) /
PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE, and the lane-level
**STATIONARY PROVED (scope) / PROVED MODULO one boundary condition (exact) / OPEN (exact residual)**.

- **STATIONARY PROVED (scope)** is available only if S0, S1, S2, S3, S4, S5, S6, S8, S9 hold on all six cells.
  Its scope is: "the record's own `F[C,Q]` (THEORY.md) at fixed `Q` = the member's own enclosed charge (`Q_rec`
  on `[0.20 x_ta, 3.5 x_ta]`; the carrier-first inverse on `[0, 0.20 x_ta]`, a data input the record does not
  supply); the record's own class (matching boundary values at both faces, regular origin `C = O(u³)`,
  `|p| < 1`); one member per cell; MKV1 stiffness; both footings separate; the six W1 CENTRAL rows as controls.
  Not claimed: stationarity under variations of `Q` (the record fixes `Q`), any global minimisation over `Q`,
  any moving or time-dependent solution, any formation history, the `mu` ladder."
- **PROVED MODULO one boundary condition (exact)** if and only if every bulk gate passes and exactly one of the
  two endpoint slots carries a nonzero defect, named with its exact coefficient.
- **OPEN (exact residual)** if any bulk residual gate fails; the exact residual is printed with its location,
  its value, its quadrature convergence and the hypothesis set it depends on.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
