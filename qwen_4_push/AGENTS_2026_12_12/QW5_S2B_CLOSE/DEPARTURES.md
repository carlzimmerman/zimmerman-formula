# QW5_S2B_CLOSE — DEPARTURES (D1..D6)

Lane QW5_S2B_CLOSE, qwen_4_push wave 2026-12-12. Every departure from the frozen plan or from the
named proof plan of `QW5_S2B_BUILD/REPORT.md`, with the Lean fact that forces it. No frozen
statement was weakened, renamed or refactored: all five are stated exactly as the wave-5 floor
states them (`qw5_s2b_close_statements.out`).

## D1 — `WLSC` consumes the uniform boundedness principle (an addition to the named plan)

The BUILD lane's plan for F4e says: "WLSC via the Bregman subgradient identity
`Q x = sup_y (Q y + dQ_y(x-y))` (no weak compactness needed)". The subgradient identity part is
exactly what is used, and no weak compactness appears. But the conclusion has to be read against
`Filter.liminf` on `R`, which is defined as `sSup {a | ∀ᶠ n, a ≤ u n}`; that is only the least
upper bound of the eventual lower bounds when the set is bounded above. The duality hypothesis
alone does not bound the sequence by elementary means (in a Banach space it does so only through
the uniform boundedness principle), so the proof additionally invokes Mathlib's `banach_steinhaus`
(`Mathlib.Analysis.Normed.Operator.BanachSteinhaus`) on the pairing functionals
`z ↦ ⟪emb (xn n), emb z⟫`, giving `‖xn n‖ ≤ C'` and hence `Qfun K (xn n) ≤ (c/a0²) C'²`
(`exists_norm_bound_of_pairing`, `Qfun_le_of_norm_bound` in `QW5C_WLSC`).

This is a strengthening of the plan's tool set, not a weakening of the frozen statement: `WLSC`
is proved with the exact frozen type and its axiom set is the standard triple. It does, however,
mean the plan's "no weak compactness needed" should be read as "no weak compactness, but the
uniform boundedness principle". A successor that wants a self-contained lane should record
Banach–Steinhaus as part of the row-S2b tool chain.

## D2 — the `NormedSpace ℝ (H a b)` instance has to be supplied by term

`Mathlib`'s instance search does not find `NormedSpace ℝ (H a b)` when the goal is elaborated in a
nested position (it does find it at top level; the failure is in the search, not in the
mathematics — the instance exists as `UniformSpace.Completion.instNormedSpace ℝ ↥(GraphSpace a b)`
and the lane's `opNorm_apply_le` supplies exactly that term). Without the workaround the operator
norm inequality `‖g x‖ ≤ ‖g‖ ‖x‖` is not elaborated:

    QW5C_Min.lean: error: failed to synthesize instance of type class NormedSpace ℝ (H a b)

`opNorm_apply_le` in `QW5C_WLSC` is therefore the standard lemma with the instance written out.
No mathematics changes: the instance is the same one every other use in the lane resolves to.
Recorded here because it is a proof-engineering departure from "just apply the library lemma".

## D3 — `WeakSeqCompact` is a `def ... : Prop`, not an axiom

The frozen criteria (§5) nominate one residual and forbid replacing it. It is stated as

    def WeakSeqCompact (a b : ℝ) : Prop := ∀ (xn : ℕ → H a b), (∃ R, ∀ n, ‖xn n‖ ≤ R) →
      ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧ ∀ ell : H a b →L[ℝ] ℝ,
        Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x))

with no proof. It is never an `axiom`, and no theorem of the lane depends on it except the one
conditional theorem `existsUniqueMin_of_weakSeqCompact`, whose own axiom set is the standard
triple. `#print axioms` over all 41 lane theorems shows no `sorryAx` and no non-standard axiom. Its
truth is argued (not claimed) in `REPORT.md` §3: `H` is isometric to a closed subspace of the
Hilbert space `WithLp 2 (L^2 × L^2)`, hence reflexive, and Eberlein–Šmulian is the missing
Mathlib theorem.

## D4 — theorem count: 83 under `QW5.S2bBuild` here vs the BUILD lane's printed 80

`QW5_S2B_BUILD/REPORT.md` prints "80 theorems under the lane namespace, non-standard 0" for the
prefix `QW5`; this lane's audit of the same imported modules prints 83 under `QW5.S2bBuild`
(and 41 under `QW5.S2bClose`). The difference is a counting difference in the audit file: the
extra declarations are equation lemmas of the shape `Foo.eq_1` that the environment walk sees
(12 such lines across both namespaces, e.g. `QW5.S2bBuild.GraphSpace.eq_1`,
`QW5.S2bBuild.ccZero.eq_1`). No axiom set differs: all 124 printed sets are exactly
`[propext, Classical.choice, Quot.sound]`, and the BUILD lane's sources are byte-identical before
and after this run (`qw5_s2b_close_anchors.out`). Nothing in the BUILD lane's files was edited.

## D5 — `poincare_H` is recorded squared, with the unsquared form as a corollary

The BUILD lane's F5(ii) prose asks for `‖incl x‖ ≤ (b - a) ‖grad x‖`. This lane proves the
sign-free squared form `‖incl x‖^2 ≤ (b - a)^2 ‖grad x‖^2` (`poincare_H`, unconditional in `a, b`,
which is what the direct method needs), and the unsquared form `poincare_H_le` for `a ≤ b` as a
corollary. Both are printed with their names in `REPORT.md` §2; neither replaces the frozen
`PoincareTest`, which is the test-level statement and is proved verbatim.

## D6 — `MidpointGap` is integrated from `formB_bregman_lower`, not from `formB_midpoint_gap`

The BUILD lane's plan says: "integrate `Spine4.S2b.formB_midpoint_gap` over `Omega`". This lane
instead instantiates the record's *primitive* `Spine4.S2b.formB_bregman_lower` at `E = R` in the
two directions `±(grad x - grad y)/2` around the midpoint and averages, which is
`formB_midpoint_gap_real` in `QW5C_Mid`; it is the same inequality (`formB_midpoint_gap` is that
averaging step with the `inner (Df p)` terms cancelling), but stated at `E = R` with no
`inner`-bookkeeping. The integrated statement is the frozen `MidpointGap`, unchanged; the axiom
set of `midpointGap` is the standard triple. Recorded because the plan named a different — and
strictly equivalent — primitive.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
