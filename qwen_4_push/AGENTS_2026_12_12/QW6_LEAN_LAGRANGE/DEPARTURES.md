# QW6_LEAN_LAGRANGE — DEPARTURES

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L1 + L3/B4). Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled:
canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

## D1 — neon L1 step 3 is inaccurate: the carrier is an implicit (Volterra) functional

Blueprint L1 says: "the entire 4-component RHS is algebraic in `(X,V,J,K)` composed with the Green
operator `(C,C_u) = G[X,lambda]` **already proved in `QW5ShortTimeGreen.lean`**". That is not what
`QW5ShortTimeGreen` contains. `greenField u1 c1 e1 f` solves the carrier equation *given a source*
`f`, and the source is `f = -eta^2 (Q-C)/(1-|p|)`, which depends on `C` itself. The carrier is
therefore an **implicit fixed point** (a Volterra integral equation with kernel
`G(u,s) = (u^3-s^3)/(3s^2)`, which vanishes on the diagonal), not an explicit operator already in
the record. Consequence: the carrier cannot be substituted into the `tau`-RHS without a separate
existence theorem, and it is residual clause (R1) below. (This was pre-registered as P1 in
`FROZEN_CRITERIA.md` section 5 and is confirmed here.)

## D2 — neon L1 step 2 is insufficient for the decode: no C^1-in-lambda lift in a C^0 slice space

Blueprint L1 says: "`CompleteSpace E` is `inferInstance` (`ContinuousMap.completeSpace` on compact
metric spaces)" — that is **true and used** here (`QW6Lag.lag2_complete`, and the whole of
`QW6LagField` section 9). But it does not close the step: the Eulerian decode
`u |-> Q(tau,u) = Qm (Lambda tau u)` needs the label map `lambda |-> X(tau,lambda)` to be C^1 in
`lambda` with derivative `J > 0`, and Picard–Lindeloef in the C^0 product `C(Icc u1 u2,R)^2` gives
`X` only as a *continuous* function of `lambda`. `J` is an independent ODE coordinate, not
`deriv (X tau)`. A C^1 slice Banach space (the sup-C^1 norm) is what carries that property, and the
pinned Mathlib has none — exactly as `QW5_SHORTTIME` REPORT section 5.1 already says. Consequence:
the label lift is residual clause (R2). (Pre-registered as P2 and confirmed.)

## D3 — the blueprint's printed tube lemma (L3) is FALSE as stated

Blueprint L3 prints the lemma with the margin condition only on the support:

    (hdom : forall x in tsupport deltaP, |p x| < 1)

That is not enough. Counterexample: `X = R`, `p = fun _ => 2`, `deltaP = 0`. `tsupport deltaP = ∅`,
so `hdom` holds vacuously, but `|p x + t deltaP x| = 2 >= 1` for every `t`, so no `eps` exists. The
correct hypothesis is `forall x, |p x| < 1` on the whole space (which the blueprint's own "drop-in
replacement" sentence does state, in the same paragraph). `QW6B4.tube_exists` carries the corrected
hypothesis; the printed version is twin W5's mutation in spirit. This is a *finding*, not a repair
of the blueprint: the record's `deltaP` has compact support inside `{p != 0}` and its background is
`p = 0`, so the corrected hypothesis holds in every configuration the record uses.

## D4 — Q3 did not reach REDUCED: no residual small enough to prove the reduction in this lane

`FROZEN_CRITERIA.md` T6 allows a residual of at most 8 clauses and requires the *reduction theorem*
(`residual -> ShortTimeCoupledSolution`) to exist for the word REDUCED. This lane proves every
ingredient of the reduction except two, and does **not** prove the reduction, so the word on Q3 is
OPEN with the residual printed (REPORT section 4). The residual is stated in Lean as
`QW6Lag.Residual` (a `structure`, so it is machine-checked to be a coherent hypothesis set) and
printed field by field; flattened it has **27 fields (11 data, 16 propositions)**, well above the
frozen T6 threshold — the residual is not small. The two clauses that are not discharged here:

* (R1) the carrier field `c(tau,lambda)` with its two `lambda`-derivatives and the `lambda`-form of
  the constraint, as a *functional* of the configuration (D1);
* (R2) the C^1-in-`lambda` label lift with `J = deriv (X tau)`, `J > 0` (D2).

Everything else in the residual is discharged by a theorem of this lane: the `tau`-evolution of
`(X,V)` is Picard–Lindeloef (`lag_picard_exists`), the ball confinement is Grönwall
(`lag_solution_mem_ball`), the four M1–M4 equations in the Eulerian frame are the chain-rule
identities of `QW6LagInverse`, and the cap is frame-free.

## D5 — the record's `Wlaw` is one-sided; the blueprint's `Ioo (-1) 1` is its `a0 = 1` reading

`SRA1_Defs.lean` defines `Wlaw a0 K s = a0^2/K * (-(s/a0) - log (1 - s/a0))` — one-sided, with
domain `s < a0`, *not* the symmetrized `-|p| - log (1-|p|)` of the blueprint. `QW6B4.wlaw` copies the
record's definition at `a0 = 1` and proves `wlaw_eq_SRA1` (the identity with the record's form), so
no definition is invented. At `a0 = 1` the record's `Wlaw` is continuous on `Ioo (-1) 1` because
`1 - s > 0` there; on `(-1, 0)` the two readings differ, and the lane's statement follows the
record, never the blueprint's symmetrization. `wlaw_bundle_on_Ioo` is therefore stated for the
record's potential.

## D6 — B4's application to the four record theorems is by citation, not re-proved

`FROZEN_CRITERIA.md` T7 allows this and requires it to be named. The four theorems
(`FEQ1.frw_field_equations`, `HIL1.total_action_stationary`, `FEQ1.hole_total_stationary`,
`BHW1.wide_total_stationary`) live behind the ~70-module import closure of
`QW4_WLAW_LOCAL`, whose own run of record took 582 s; importing it would have tripled this lane's
build for a hypothesis transfer of one line. What is machine-checked here is exactly what they
consume: `ContinuousOn (Wlaw 1 K) (Icc (-(1/2)) (1/2))`, `Wlaw 1 K 0 = 0`,
`HasDerivAt (Wlaw 1 K) 0 0` (`QW6B4.wlaw_bundle_on_Ioo`), plus the open-domain transfer
(`continuousOn_Icc_of_Ioo`) that replaces their `Continuous W` hypothesis. The application is
`QW4_WLAW_LOCAL`'s `wlaw_total_action_stationary`, `wlaw_hole_total_stationary`,
`wlaw_wide_total_stationary`, `wlaw_frw_field_equations`, at pin `d069450d3b`.

## D7 — the `(J,K)` variational block is stated but not built

Blueprint L1 prints a fourth ODE for `K = partial_lambda V`. Its right side needs `W''`, `q'` and
the carrier's `lambda`-gradient `c_lambda`, and — decisively — the pair `(J,K)` cannot certify that
`J` *is* `deriv (X tau)`: that is an identity between a state component and a derivative, and it is
the same gap as D2. The lane therefore builds the `(X,V)` block (which is closed: the force law
depends on `X` only, through the carrier value) and the *transport/force equivalence* that the block
feeds, and prints `(J,K)` as part of the residual rather than pretending the ODE block closes the
label lift.

## D8 — dimensionless, no a0 in any Lean statement

Every Lean statement in this lane is dimensionless (`u1, u2, eta, xm, p0, Qmax, Cmax, Lc, LipW, MW,
MV, KV, KB, T*`) and no `a0` enters any theorem. The two footings never meet in any statement of
this lane; the record's `a0` values appear in the headers only.

## D9 — the epsilon in `tube_exists`

The lane's proof takes `eps = (1 - |p x0|) / (2 * (|deltaP y0| + 1))`, where `x0` minimises
`1 - |p|` and `y0` maximises `|deltaP|` on the compact support. The constant is not claimed to be
optimal; nothing in B4 needs optimality.

## D10 — what the lane does *not* claim about CHAIN5

The lane does **not** claim that `ShortTimeCoupledSolution` is closed, and it does **not** claim that
the record's CHAIN step 5 changes word. It proves that the Lagrangian route removes the derivative
loss (T2), gives the existence and the confinement unconditionally, and gives the frame dictionary;
it names the two clauses (R1, R2) that the next wave must supply. No gate word is touched.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
