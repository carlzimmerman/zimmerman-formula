# QW5_S2B_MULTID — DEPARTURES (D1..D10)

Every departure from the frozen plan of FROZEN_CRITERIA.md, the S2B_BUILD/S2B_CLOSE design, or the
1-D template, with its reason. No threshold, no constant and no frozen statement was moved to make
a result come out: D1 and D6 are the two substantive ones and they make the *word* weaker, not
stronger.

## D1 — `F3` (`HasWeakDeriv`) is left as a named `def : Prop`; the multi-D integration by parts behind it is not formalised

The frozen `F3` is the weak-derivative identity `∫ (incl x) (fderiv phi · v) + ∫ ⟪grad x, v⟫ phi = 0`
for every test `phi` and every direction `v`. Proving it needs the multi-dimensional
integration-by-parts at the test level (`∫ phi ∂_v u + ∫ (∂_v phi) u = 0`), which the 1-D lane got
from `MeasureTheory.integral_mul_deriv_eq_deriv_mul_of_integrable`. The pinned Mathlib offers two
routes and neither is usable here without substantial extra machinery:

* `MeasureTheory.integral_divergence_of_hasFDerivAt_off_countable_of_equiv` needs a `Preorder` on the
  domain compatible with the box order; `EuclideanSpace ℝ (Fin d)` carries **no** `Preorder`
  instance in `mathlib 85e3a25e006c`, and inventing one locally would put an order instance into an
  inner-product type for the sake of one lemma;
* the "differentiate the translation-invariant integral at `t = 0`" route needs
  differentiation under the integral with a moving compact support.

`HasWeakDeriv` is therefore stated exactly, as a `def`, and reported `PROVED MODULO` = not proved.
It is a *descriptive* property of `H` (what the elements of the completion are); nothing in
`MidpointGap`, `StrictConvexQ`, `WLSC`, `PoincareTest`, `WeakSeqCompact` or `ExistsUniqueMin`
consumes it. That does not make it proved; it is reported as a named gap in REPORT.md.

## D2 — `SmoothCC` is written `ContDiff R (⊤ : ℕ∞)`, the same class as the record's `C_c^inf`

With the `ENNReal` scope open (needed for `Lp ... 2 ...` and for `Fact (1 ≤ (2 : ℝ≥0∞))`), the
token `∞` is ambiguous between `ℝ≥0∞` and `ℕ∞ω` in this toolchain, so `ContDiff ℝ ∞` no longer
elaborates. `⊤ : ℕ∞` is the same smoothness degree. The class of test functions is unchanged.

## D3 — the lane carries its own name `grd` for the gradient

`grd u x := (InnerProductSpace.toDual ℝ E).symm (fderiv ℝ u x)`. `grd_eq_gradient` shows it is
Mathlib's `gradient` (`rfl`), and `grd_eq_deriv` shows it is the record's `deriv` at `E = ℝ`.
Reason: `rw [gradient]` does not fire when the field `𝕜` is an implicit metavariable, and the lane
needs the definitional unfolding in eight places. No mathematics changes.

## D4 — `phidens` uses `phi K.a0 (‖grad x‖ / 4)`; the 1-D lane wrote `phi K.a0 (|grad x| / 4)`

The scalar entering the record's density is the **norm of the vector gradient**; at `E = ℝ` the two
coincide. `phi` is monotone and non-negative on `[0,∞)` and `phi_le_sq` still bounds it by the
squared norm, so `integrable_phi_grad` and `phidens_pos` carry over with `‖·‖` for `|·|`. No
threshold moves.

## D5 — the coercivity offset is `2 K.c (muOmega Omega).real univ`, not `2 K.c (b-a)`

`Qfun_coercive` carries the volume of `Omega`, which is `b - a` for the record's interval. The
volume hypothesis `IsFiniteMeasure (muOmega Omega)` is discharged for every `Omega` inside a compact
set (`isFiniteMeasure_restrict_of_subset_compact`, `isFiniteMeasure_of_subset_closedBall`) — the
ball and the cube are both of that shape — and separately for the interval
(`isFiniteMeasure_μΩ_interval`).

## D6 — the frozen word list has no "two named gaps" entry, so `d ≥ 2` is reported `OPEN`

For `d ≥ 2` exactly **two** named `def : Prop` remain unproved: `PoincareTest C Omega` (the analytic
input; it is the *only* thing between the machinery and `ExistsUniqueMin`) and `HasWeakDeriv`
(D1; descriptive only). V2 of FROZEN_CRITERIA requires that *every other* statement of F1–F6/W be
proved, which `HasWeakDeriv` is not, and V1 requires everything. Neither V1 nor V2 is therefore
available for `d ≥ 2`, and the class word is V3 `OPEN (step)` with both steps named, even though
`ExistsUniqueMin` for `d ≥ 2` is proved modulo `PoincareTest` alone and nothing else is missing.
This understates the progress; it is stated rather than papered over, and the frozen rules are not
renegotiated after the fact.

## D7 — the boundedness step of the direct method is re-derived, not copied

The 1-D `existsUniqueMin_of_weakSeqCompact` used `hBpos : 0 < b - a` in the boundedness argument.
The port needs no such positivity: `A ||y||^2 - ||ell|| ||y|| - B < 1` with `A > 0` and `B ≥ 0`
gives `||y|| <= max 1 ((||ell|| + B + 1)/A)` directly. The frozen statement of `ExistsUniqueMin` is
unchanged; only the proof of the auxiliary bound differs, and it is strictly weaker in hypotheses.

## D8 — `QW5S2B_Phi` is imported, not re-proved

`QW5S2B_Phi` (the scalar facts about `phi a s = s^3/(a+s)`) has no interval and no dimension in it.
It is imported unchanged from `QW5_S2B_BUILD` and recompiled from source in the anchor closure
(`qwmd_build.out`, `qwmd_anchors.out`), so the axiom audit still covers it transitively.

## D9 — the record's `S2b/` folder is untracked, so it is pinned by SHA-256, not by commit

`closure_2026_12_11/SPINE4_lean_foundations/S2b/` is `??` in `git status` of the record. `SOURCES.md`
says so, and `qwmd_anchors.out` prints the SHA-256 of `S2b/FormB.lean` before and after the run.

## D10 — the build script's twin rule is the 1-D lanes' rule, verbatim

Twins must exit non-zero with an error **inside the twin file**; controls must exit 0 with no error.
Five twins (`QWMD_T1..T5`) and five controls. No twin compiled, no control failed
(`qwmd_twins.out`).

## D11 — `PoincareTest` for `d >= 2` is now PROVED for bounded `Omega`; D6's "two named gaps" is superseded

At the rescued state `QWMD_PoincareD.lean` did not exist, `PoincareTest C Omega` was unproved for
`d >= 2`, and D6 reported the class `OPEN` with two named gaps (`PoincareTest`, `HasWeakDeriv`). This
continuation adds `QWMD_PoincareD.lean`, which proves `PoincareTest C Omega` for **every bounded
measurable `Omega`** in `d = 2` (GNS at `p = 1`, `q = 2` plus the Holder `L^1 -> L^2` step) and
`d >= 3` (GNS at `p = q = 2`), with explicit constants (`poincareTest_of_finrank_two`,
`poincareTest_of_three_le`, `exists_poincareTest_of_bounded`). Consequently `ExistsUniqueMin` is
proved for the ball, the closed ball, the cube and every bounded measurable `Omega`
(`existsUniqueMin_of_bounded`, `existsUniqueMin_ball`, `existsUniqueMin_closedBall`,
`existsUniqueMin_cube`), and the class word is CLOSED on the scope of REPORT.md §2. D6's text is kept
as the record of the rescued state; it no longer describes the final lane. `HasWeakDeriv` remains the
one unproved frozen statement, exactly as D1 says.

## D12 — the frozen V1 wording "every measurable set of finite volume" is NOT claimed, and is false in `d >= 2`

The frozen `PoincareTest C Omega` is false for some unbounded measurable `Omega` of finite volume in
`d >= 2`: a disjoint union of corridors of lengths `L_n -> infinity` with summable areas has
Poincare ratio `~ L_n^2 -> infinity`, so no single `C` exists (REPORT.md §5). The literal V1 scope is
therefore unattainable in `d >= 2`, not for lack of proof but because the frozen statement fails
there. The lane word claims the frozen task scope (ball and cube, `d = 1, 2, 3`) and, beyond it, every
bounded measurable set; it does not claim unbounded finite-volume sets. In `d = 1` the frozen clause
is not false (`C = vol(Omega)^2` suffices), but this lane still proves only the interval class there.
This departure narrows the claimed scope; it does not move a threshold and does not strengthen a word.

## D13 — a sixth twin/control pair `QWMD_T6` is added to D10's five

`QWMD_T6_twin.lean` applies the `n >= 3` theorem at `n = 2`, where `2 < finrank` is false; it must
fail and does. `QWMD_T6_twin_control.lean` states the `n = 2` theorem with the Holder factor
`vol(Omega)^(1/2)` and compiles. This adds testing of the new dimension split; it removes no twin and
weakens no rule. Counts: 6/6 twins fail, 6/6 controls compile (`qwmd_twins.out`).

## D14 — the cube is instantiated as the closed box `[0,L]^d`

The frozen question says "ball and cube" without fixing open/closed. `existsUniqueMin_cube` uses the
closed box, transported from `Set.pi Set.univ (fun _ : Fin d => Set.Icc 0 L)` along
`EuclideanSpace.equiv (Fin d) R`; it is compact, hence measurable and bounded, and
`existsUniqueMin_of_bounded` applies. The open ball `Metric.ball c r` and the closed ball
`Metric.closedBall c r` are separate instances. C_c^inf of the closed box is the class of smooth
functions whose (compact) support lies in the box.

## D15 — the build script's statement capture is broadened

`build_qwmd.py` now writes the full printed types of every `#check` in `QWMD_AxAll.lean` to
`qwmd_statements.out` (the rescued regex captured only single-line signatures beginning with `(`).
This is a capture improvement only: no theorem, constant, hypothesis or word changes.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
