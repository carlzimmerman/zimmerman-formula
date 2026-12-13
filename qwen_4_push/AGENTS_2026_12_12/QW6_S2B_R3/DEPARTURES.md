# QW6_S2B_R3 — DEPARTURES

Lane QW6_S2B_R3, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. Every departure from `FROZEN_CRITERIA.md` (committed alone as `b71ded41a3`) is listed here.
None of them changes a frozen threshold, a word ladder, or the failure rules; none moves a scope
claim upward.

## D1 — E1: the Gateaux derivative is proved for *every* `v : H Omega`, not only for test functions

The frozen E3 wording asked for the Gateaux derivative "along test functions". The lane proves
`gateaux_hasDerivAt` for every `v` in the completion: `K.Pf_line` is the pointwise derivative and
Mathlib's derivative-under-the-integral lemma applies to any `L^2` direction `v` because the
pointwise bound `‖⟪Df (a + t•b), b⟫‖ ≤ (2c/a0^2)(‖a‖ + ‖b‖)‖b‖` is integrable for every pair of
`L^2` gradients. The test-function form is a corollary (`el_of_min_test`). This is a *stronger*
statement than the frozen one; nothing else is affected.

## D2 — E2: the renormalisation is carried inside the functional (a background `G : H Omega`)

The frozen E2 asked to "bound the renormalised minimisers (subtract the Newtonian/background part,
as SOB1 A7 does)". The lane realises the renormalised minimiser as the minimiser of
`renormFun K R G = Qfun K - <R, grad .> - <Df (grad G), grad .>` with a fixed background `G` and a
residual source flux `R`. This is the QW5_S2bMulti functional shape, so its unique minimiser is the
record's `existsUniqueMin` with no new existence theory. Why this reading: for the *unshifted*
Dirichlet minimiser the A7 weight `wt (kappa) a0 0` vanishes at `a = 0` (SOB1 A7 N3: the monopole
gradient is zero at the origin), so the unshifted bound is vacuous near the origin; the shift inside
the functional makes both the shifted energy identity and the uniform bound unconditional (E1 is
applied at `v = u - G`). The statement of E2 is not weakened: the bound is the same
`∫ wt … ‖grad u - grad G‖² ≤ ∫ ‖R‖² / wt …` and it contains no ball radius.

## D3 — W4 twin: re-frozen mutation

The frozen W4 text ("the shifted identity with the zero-flux hypothesis `∫ b = 0` dropped") no
longer matches the lane: the lane's `shift_energy` needs no zero-flux hypothesis, because the
background is inside the functional, so `el_renorm` at `v = u - G` already gives the identity. The
twin was re-frozen before the run as "the shifted identity with the background part of the source
dropped" (claiming `∫⟪Df(∇u)-Df(∇G),∇u-∇G⟫ = ∫⟪R,∇u⟫`), which is false in general and fails to
compile as required. Control: the true identity compiles.

## D4 — W2 twin: the frozen mutation "restrict to `grad v = 0`" is a tautology

The frozen W2 proposed asserting the weak equation only against `v` with `grad v = 0`. Since
`subgradFun K u v = ⟪DfLp K u, grad v⟫` and `ell` is not assumed to vanish there, that mutation is
not automatically false (a zero-gradient `v` is an element of `ker grad`, which by `GradInj` is
`{0}` and the equation at `0` is `0 = 0`). A twin that is true would violate K2 rather than the
criteria. It was re-frozen as "the weak equation claimed without the minimiser hypothesis", which
is false and fails as required. Control: the theorem with the hypothesis compiles.

## D5 — The `l = 0` Hardy inequality is cited, not used

`01_OPEN_QUESTIONS.md` E2 names the `l = 0` Hardy inequality as a tool. The lane's E2 is in the
flux form with a nonzero background, so no Hardy step is needed for the gradient bound (this is
SOB1 A9's point: `bound3` needs no Hardy step). The record's Hardy step
(`SOB1.RN.hardy_1d`, `SOB1.EX.uniform_bound_radial`) is cited as the tool for the *scalar-source*
version, which this lane does not formalise. Recorded rather than manufacturing a use.

## D6 — The residual is the record's `ExistsR3` class membership, not one step

The frozen word ladder allowed one named residual. The lane returns two named `def`s —
`TightOn` (E3's local energy tightness) and `ExhaustionLimitInClass` (E4: the exhaustion limit is a
C^1 weak solution in the SOB1 decay class) — and REPORT.md decomposes the second into its exact four
named pieces. Naming them separately is more honest than folding them into one; the word used is
`PROVED MODULO` with both names printed, which the ladder allows as "the exact named step that
stays open" (here: steps).

## D7 — Build timing and axiom-audit bookkeeping

The build compiles the entire SOB1/QWMD import closure from source (the record's own lake build
folder is off `LEAN_PATH`), so the wall time is dominated by the record modules, not by this lane's
four modules. The axiom audit walks every `thmInfo` under `QW6.S2bR3`; `def`s (`ofTest`, `srcFun`,
`fluxFun`, `kappa`, `renormFun`, `DfLpMap`, `TightOn`, `ExhaustionLimitInClass`) are not theorem
declarations and are therefore not in the audited set. This is stated so the count is not read as
covering them.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
