# QW6_LEAN_LAGRANGE — FROZEN CRITERIA

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L1 + B4). Committed ALONE,
before any Lean file, script, number or build output exists in this folder. Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled:
canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

## 1 · The frozen question

Five items, frozen as asked. Q1 and Q4 are the record's named steps (`QW5_SHORTTIME` REPORT section 10
item 1; `01_OPEN_QUESTIONS.md` B4 / neon L1, L3-B4); Q2, Q3 and Q5 are the sub-items the blueprint
states for them.

- **Q1 (Lagrangian formulation).** Build in Lean, for the frozen M1–M4 system in the u-form
  (THEORY.md M1–M4; `QW5Chain5.MovingFields`), the Lagrangian reformulation: the ODE system in
  `lambda` for `(X, V, J, K)`, the Lipschitz constants from the record's bounded-data hypotheses,
  Picard–Lindeloef on `C(Icc lambda1 lambda2, R)^4`, and the inverse-function step
  (`HasStrictDerivAt.localInverse` for the `lambda <-> u` map).
- **Q2 (equivalence).** State and prove the Lagrangian `<->` Eulerian equivalence on the overlap, so
  the frozen M1–M4 data map without derivative loss: E1 (transport), E2 (force) and the carrier
  constraint (E4), each as a theorem.
- **Q3 (`ShortTimeCoupledSolution`).** Close it with ZERO bundle hypotheses, or state the exact
  residual hypothesis (named, printed) if a gap remains.
- **Q4 (B4 tube lemma).** Implement the blueprint's L3 tube lemma and prove `Wlaw` stationarity on
  `Ioo (-1) 1` if it fits.
- **Q5 (machine check).** Build exit 0 from source outside the repository with the record lake
  folder OFF `LEAN_PATH`; `#print axioms` over every theorem; twins FAIL on content; controls
  COMPILE.

## 2 · The words, and exactly what earns them

Only these four words are used, in this order of precedence:

- **UNCONDITIONAL** — Q3 holds as a Lean theorem whose only hypotheses are the frozen initial data
  `Qm Cm eta u1 u2` (plus `0 < u1`, `u1 <= u2` and the printed admissible-data bounds). No named
  structure, no bundle, no `sorry`.
- **REDUCED (named hypothesis)** — Q3 holds as a Lean theorem from a printed `structure` whose every
  clause is a *named analytic object*: a field, its derivative data, or an initial condition. The
  reduction theorem must carry the `structure` as its ONLY hypothesis group, and the structure must
  not contain, verbatim or by unfolding, `MovingFields`, `ShortTimeCoupledSolution`, or any
  proposition whose conclusion is the conclusion of Q3. The report must print, clause by clause,
  which clause is (a) discharged by a theorem of this lane, (b) discharged by a record theorem cited
  with pin, (c) the residual.
- **OPEN (step)** — the named step is not reached; the step is named.
- **REFUTED** — a pre-registered expectation (section 5) or a blueprint claim is shown false, with
  the failing statement printed.

A lane word of UNCONDITIONAL requires the *whole* of Q1–Q5; a REDUCED word on Q3 does not weaken
Q1, Q2 or Q4, which are reported on their own.

## 3 · Frozen thresholds

- **T1 (space).** The Lagrangian slice space must be a Mathlib type with `NormedAddCommGroup ℝ E`,
  `NormedSpace ℝ E`, `CompleteSpace E` obtained by `inferInstance` from pinned Mathlib (no new
  axiom, no new instance invented by this lane beyond `abbrev`). PASS iff the instances are found by
  `inferInstance` in a compiled module.
- **T2 (no derivative loss).** A theorem must state, and Lean must check, that the `tau`-RHS at a
  label `lambda` depends on the state only through *pointwise evaluations* at `lambda` — i.e. two
  states that agree at `lambda` (in the slots the RHS reads) have equal RHS values at `lambda`.
  This is the formal content of "zero lambda-derivatives on the RHS". A statement that merely
  *writes* the RHS without derivatives does not count; the congruence theorem must be proved.
- **T3 (constants).** The bound `M` and the Lipschitz constant `L` used by Picard–Lindeloef must be
  *proved* from printed bounded-data hypotheses (`xmin`, `Qmax`, `Cmax`, `p0`, `LipW`, `MW`,
  `Lc`, `Mcu` and the like), as explicit formulas in those constants — not measured, not assumed,
  not fitted. PASS iff the bound theorem and the Lipschitz theorem compile with those hypotheses and
  no others beyond the admissible ball.
- **T4 (time).** The existence interval must be the explicit `T* = min (a/(2M)) (1/(2L))` with
  `a = 1`, and `T* > 0` must be a theorem from `0 < M`, `0 < L`.
- **T5 (equivalence).** E1, E2 and E4 must each be a compiled theorem whose hypotheses are derivative
  data (chain-rule values), not the Eulerian equations themselves. Every theorem must print which
  hypotheses it consumes.
- **T6 (residual minimality).** The named residual of Q3 must contain **at most 8 clauses**, and
  every clause must be one of: a field, a derivative datum, an initial condition, a monotonicity /
  surjectivity datum, or an equation of the *Lagrangian* system. A residual clause that is an
  *Eulerian* statement (any equation with `deriv (Q tau) u`-shaped objects, or any statement about
  `decode`) is a conclusion-smuggling clause and forces the word OPEN.
- **T7 (B4).** The tube lemma must be the blueprint's statement, proved: for `p deltaP : X -> R`
  with `p` continuous, `deltaP` continuous with compact support, and `forall x in tsupport deltaP,
  |p x| < 1`, there is `eps > 0` with `forall |t| < eps, forall x, |p x + t * deltaP x| < 1`.
  The stationarity claim must be a compiled theorem for the record's own `Wlaw` at `a0 = 1` on the
  open domain `Ioo (-1) 1`; if the record's four stationarity theorems cannot be imported, the
  application is by citation and the item is reported REDUCED (name the citation), never PASS.
- **T8 (machine check).** Exit 0 build from source into an empty folder OUTSIDE the repository, with
  the record's own lake build folder off `LEAN_PATH`; `#print axioms` over every theorem under this
  lane's namespace; axioms subset `{propext, Classical.choice, Quot.sound}` and non-standard count
  `0`; zero `sorry`/`admit`; every twin FAILS on content (non-zero exit with an error inside the
  twin file); every control COMPILES. A twin that compiles means the criteria were wrong and must be
  reported in `DEPARTURES.md`.

## 4 · Controls and twins (frozen before the run)

Each twin is the lane's own theorem with one mathematical mutation that must break the *content*
(not the syntax), and its control is the same file with the mutation undone:

- **W1** `lagRHS` congruence: a twin asserting the RHS *changes* when only a non-read slot changes
  (so the twin contradicts a proved theorem, not the compiler's mood).
- **W2** the bound: a twin claiming `M < 1` at data whose proved bound is `>= 1`.
- **W3** the inverse derivative: a twin claiming `d lambda / d u = J` instead of `1/J`.
- **W4** E1: a twin dropping the label-velocity term (the `Lambda_dot = -V/J` relation), so `Q_tau`
  alone is claimed to vanish.
- **W5** B4 tube: a twin replacing `|p| < 1` on the support by `|p| <= 1` (a closed cap), which must
  fail because the uniform margin `m > 0` is what the proof consumes.

Verdict rule: 5/5 twins fail and 5/5 controls compile, or the machine check is FAIL and no word is
issued.

## 5 · Pre-registered expectations (stated BEFORE any Lean file exists)

Reading the blueprint against the record's own Lean, two gaps are visible before a line is written,
and they are frozen here so the run can only *confirm* or *refute* them:

- **P1.** Neon L1's sentence "the entire 4-component RHS is algebraic in `(X,V,J,K)` composed with
  the Green operator `(C,C_u) = G[X,lambda]` already proved in `QW5ShortTimeGreen.lean`" is
  **expected to be inaccurate**: `QW5ShortTimeGreen.greenField` solves the carrier equation *given a
  source* `f`, and the source is `f = -eta^2 (Q-C)/(1-|p|)`, which depends on `C` itself. The
  carrier is therefore an *implicit* (Volterra) functional of the configuration, not an explicit
  operator already in the record. Predicted consequence: the carrier enters the residual.
- **P2.** The blueprint's step 2 ("`CompleteSpace E` is `inferInstance`") is expected to be
  **insufficient for the decode**: Picard–Lindeloef in `C(Icc,u)^4` gives a solution continuous in
  `lambda`, but the Eulerian decode `u |-> Q(tau,u)` needs the label map `lambda |-> X(tau,lambda)`
  to be C^1 in `lambda` with derivative `J > 0` (the inverse-function step). A `C^0` slice space
  cannot carry that; a Banach space of C^1 functions with the C^1 norm is what would, and it is
  expected absent from pinned Mathlib (as `QW5_SHORTTIME` section 5.1 already states). Predicted
  consequence: the word is **REDUCED**, with the residual containing (a) the carrier Volterra
  functional and (b) the C^1-in-`lambda` label lift.

If either expectation is refuted by a compiled theorem, the report says so with the theorem printed,
and the word follows the theorems — not this section.

## 6 · Failure rules

1. A fabricated number, a `sorry`, an `admit`, a custom `axiom`, or a non-standard axiom in any
   printed set: the lane word is VOID and the run is reported FAIL. No exceptions.
2. A twin that compiles: `DEPARTURES.md` records that the criteria were wrong; the machine check is
   FAIL until the twin is repaired *by strengthening the criteria*, never by weakening the twin.
3. A hypothesis smuggled into the residual that mentions the conclusion (T6): word OPEN.
4. A record file edited, a lakefile touched, or a commit that sweeps a foreign path: the run is
   inadmissible; the anchors output must show every record source SHA-256 unchanged.
5. If the record modules needed for Q4 do not compile in this environment, Q4 is reported on the
   self-contained part (tube lemma + `ContinuousOn` on the open domain + `Wlaw` continuity) with the
   application by citation, word REDUCED, and the failing module printed.

## 7 · Deliverables

`FROZEN_CRITERIA.md` (this file, committed alone first), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
the Lean modules, `scripts/build_qw6lag.py`, the captures `qw6lag_build.out`, `qw6lag_axioms.out`,
`qw6lag_anchors.out`, `qw6lag_twins.out`, `qw6lag_statements.out`, `QW6_LEAN_LAGRANGE_results.json`,
`twins/` and `twins/controls/`. Scratch stays in `_scratch/` and is not committed. No absolute
repository paths inside committed outputs. Every deliverable file ends with the termination line.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
