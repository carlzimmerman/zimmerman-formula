# QW5_WSEQ — REPORT (row S2b: the last residual, `WeakSeqCompact`, proved)

Lane QW5_WSEQ, qwen_4_push wave 2026-12-12. Information only: this lane adopts nothing, writes no
gate word for the record, and edits no record file. kappa = 1/2, the share 5.41 and L* stay FITTED.
Footings (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never pooled; this lane
is pure functional analysis on the static AQUAL sector and prints no footing number at all.

Criteria: `FROZEN_CRITERIA.md`, committed ALONE first as `85f427486b`, not edited afterwards.
Build: `build_qw5wseq.py`; captures `qw5wseq_build.out`, `qw5wseq_axioms.out`,
`qw5wseq_statements.out`, `qw5wseq_twins.out`, `qw5wseq_anchors.out`; numbers `qw5w_numbers.py` ->
`QW5_WSEQ_results.json`.

## 1. Verdict — lane word

**WEAKSEQ PROVED + EXISTSUNIQUEMIN CLOSED.**

Both frozen targets are theorems in Lean 4.34.0-rc2 against the pinned Mathlib
`85e3a25e006c35636f0e53b0e9296caca2685bc0`, with the standard axioms only:

    QW5.Wseq.weakSeqCompact (a b : ℝ) : QW5.S2bClose.WeakSeqCompact a b
    QW5.Wseq.existsUniqueMin (K : SOB1.Coef) (a b : ℝ) (ell : QW5.S2bBuild.H a b →L[ℝ] ℝ) :
      QW5.S2bBuild.ExistsUniqueMin K a b ell

with `#print axioms` exactly

    QW5.Wseq.weakSeqCompact : [propext, Classical.choice, Quot.sound]
    QW5.Wseq.existsUniqueMin : [propext, Classical.choice, Quot.sound]

The frozen statement is the imported `def` itself — `QW5.S2bClose.WeakSeqCompact (a b : ℝ) : Prop`
as printed in `qw5wseq_statements.out` — not a re-declaration: this lane proves the predicate
`QW5_S2B_CLOSE` left open, verbatim, and consumes the imported conditional theorem
`existsUniqueMin_of_weakSeqCompact` at that proof. Row S2b's existence+uniqueness is unconditional.

The previous lane's word for row S2b was "PROVED MODULO one named step (exact)". That step is now
proved, so this lane's word is the upgrade the frozen criteria allow and no other.

## 2. The question, as frozen

`QW5_S2B_CLOSE` (commit `ea58fb92c4`, criteria `4ba9ff6d80`) reduced row S2b to exactly one
unproved statement (its REPORT §3, its `QW5C_Min.lean`):

    def WeakSeqCompact (a b : ℝ) : Prop :=
      ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
        ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
          ∀ ell : H a b →L[ℝ] ℝ,
            Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x))

with `H a b := UniformSpace.Completion (GraphSpace a b)`, `GraphSpace a b ⊆ Ambient a b =
WithLp 2 (L²(Ω) × L²(Ω))` the `ℝ`-span of the graph image of `C_c^∞((a,b))`, `Ω = Ioo a b`,
`μΩ = volume.restrict (Ioo a b)` (`QW5_S2B_BUILD`, commit `45bb388021`). The question was frozen as:
prove it for every `a b : ℝ`, and close `ExistsUniqueMin` through the imported theorem. No
hypothesis, quantifier or conclusion of either statement was changed.

## 3. Inventory: what the pinned Mathlib actually has (and what it does not)

All `file:line` refer to `.lake/packages/mathlib` at rev `85e3a25e006c…`, read from the source on
disk, not assumed from another version.

### 3.1 Present, and load-bearing for this lane

| fact | name | location |
|---|---|---|
| Banach–Alaoglu (dual closed balls weak-* compact) | `WeakDual.isCompact_closedBall` | `Analysis/Normed/Module/WeakDual.lean:269` |
| Banach–Alaoglu, polar form | `WeakDual.isCompact_polar` | `Analysis/Normed/Module/WeakDual.lean:313` |
| bounded + closed ⇒ compact in the weak dual | `WeakDual.isCompact_of_bounded_of_closed` | `Analysis/Normed/Module/WeakDual.lean:239` |
| **Sequential** Banach–Alaoglu (separable `E`) | `WeakDual.isSeqCompact_closedBall` | `Analysis/Normed/Module/WeakDual.lean:369` |
| sequential weak-* compactness, bounded+closed sets | `WeakDual.isSeqCompact_of_isBounded_of_isClosed` | `Analysis/Normed/Module/WeakDual.lean:350` |
| weak-* compact sets of a separable space are metrizable | `WeakDual.metrizable_of_isCompact` | `Analysis/Normed/Module/WeakDual.lean:340` |
| weak-* convergence = pointwise convergence | `WeakDual.eval_continuous` | `Topology/Algebra/Module/Spaces/WeakDual.lean:172` |
| weak topology as a type synonym, `toWeakSpace` | `WeakSpace`, `toWeakSpace`, `toWeakSpaceCLM` | `Topology/Algebra/Module/Spaces/WeakDual.lean:201,253,258` |
| weak closure of convex sets = closure | `Convex.toWeakSpace_closure` | `Analysis/LocallyConvex/WeakSpace.lean:42` |
| compactness of bounded weak-* closed sets transferred to the weak topology | `NormedSpace.isCompact_closure_of_isBounded` | `Analysis/Normed/Module/DoubleDual.lean:145` |
| the weak → weak-* bidual map is a topological embedding | `NormedSpace.isEmbedding_inclusionInDoubleDualWeak` | `Analysis/Normed/Module/DoubleDual.lean:132` |
| **Fréchet–Riesz** (a Hilbert space is its own dual) | `InnerProductSpace.toDual` | `Analysis/InnerProductSpace/Dual.lean:135` |
| Riesz inverse evaluation | `InnerProductSpace.toDual_symm_apply` | `Analysis/InnerProductSpace/Dual.lean:177` |
| completion of an inner product space is one | `UniformSpace.Completion.innerProductSpace` | `Analysis/InnerProductSpace/Completion.lean:89` |
| subspaces inherit the inner product | `Submodule.innerProductSpace` | `Analysis/InnerProductSpace/Subspace.lean:36` |
| `WithLp 2 (E × F)` carries the `L²` product inner product | `WithLp.instProdInnerProductSpace` | `Analysis/InnerProductSpace/ProdL2.lean:32` |
| `Lᵖ` of a separable measure is second countable (needs `1 ≤ p`, `p ≠ ∞`) | `Lp.SecondCountableTopology` | `MeasureTheory/Measure/SeparableMeasure.lean:427` |
| separable measure from countable generation + s-finiteness | `instance [CountablyGenerated X] [SFinite μ] : IsSeparable μ` | `MeasureTheory/Measure/SeparableMeasure.lean:382` |
| restriction of an s-finite measure is s-finite | `instance [SFinite μ] (s : Set α) : SFinite (μ.restrict s)` | `MeasureTheory/Measure/Typeclasses/SFinite.lean:75` |
| completion of a separable space is separable | `DenseRange.separableSpace` | `Topology/Bases.lean:378` |
| sequential compactness in uniform spaces | `IsSeqCompact`, `IsSeqCompact.exists_tendsto` | `Topology/Defs/Sequences.lean:71`, `Topology/Sequences.lean:349` |
| `IsCompact ⇒ IsSeqCompact` (first countable) | `IsCompact.isSeqCompact` | `Topology/Sequences.lean:288` |
| Hilbert spaces are inner-product spaces from the norm (Fréchet–von Neumann–Jordan) | `InnerProductSpace.ofNorm` | `Analysis/InnerProductSpace/OfNorm.lean:207` |

### 3.2 Absent from the pinned Mathlib

- **No Eberlein–Šmulian theorem.** `grep -ri "eberlein\|smulian\|šmulian"` over `Mathlib/` returns
  nothing.
- **No reflexivity predicate** for Banach spaces and no "weak topology on a reflexive space"
  development; the only `reflexive` hits in the tree are about reflexive *relations*.
- **No weak-convergence predicate** (`WeakConvergence`, `tendsto_weak`, "weakly convergent"):
  nothing. Weak convergence has to be phrased, as the frozen `def` does, by the duality pairing.
- **No sequential weak compactness of the ball of a Hilbert space**, and no instance
  `TopologicalSpace.SeparableSpace (UniformSpace.Completion …)` — a completion of a separable space
  is separable only through `DenseRange.separableSpace`, not by instance search.
- **No `NormSMulClass` instance for `UniformSpace.Completion`** (see D3), and `norm_neg`,
  `norm_zero`, `norm_smul` do not rewrite on `H a b` directly because the term carries
  `UniformSpace.Completion.instNorm`. This is an instance diamond in the pinned `Completion`, not a
  defect of this lane; it is worked around through the record's own isometry (`norm_neg_H`).

### 3.3 The inventory finding that matters

The `QW5_S2B_CLOSE` REPORT §3 (and its D3) stated: "The pinned Mathlib contains Banach–Steinhaus
and Banach–Alaoglu for the weak dual, but no weak topology on a reflexive Banach space and no
Eberlein–Šmulian theorem, so the statement is named rather than proved."

That reading is correct about Eberlein–Šmulian but **incomplete**: the pinned tree does contain the
*sequential* Banach–Alaoglu theorem (`WeakDual.isSeqCompact_closedBall`, `WeakDual.lean:369`), and
its docstring TODO at `WeakDual.lean:94–95` — "Add the sequential Banach-Alaoglu theorem" — is
stale, the theorem being implemented below it. Combined with Fréchet–Riesz
(`InnerProductSpace.toDual`), sequential Banach–Alaoglu *is* Eberlein–Šmulian for a Hilbert space:
reflexivity is exactly the Riesz identification. That is the whole of the gap, and it was closable
inside the pin. The residual was therefore a missing *assembly*, not a missing theorem.

## 4. The proof architecture, and where each step lives in Lean

P1 (`QW5W_Hilbert.lean`, 5 declarations). For a real Hilbert space `E`
(`[NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]
[TopologicalSpace.SeparableSpace E]`):

1. `evalFunctional x : WeakDual ℝ E := StrongDual.toWeakDual ((InnerProductSpace.toDual ℝ E) x)`
   with `evalFunctional_apply : evalFunctional x z = ⟪x, z⟫` and
   `norm_evalFunctional : ‖(evalFunctional x).toStrongDual‖ = ‖x‖` (Riesz is an isometry).
2. `exists_pairing_tendsto_subseq`: for `‖xn n‖ ≤ R`, the sequence of functionals
   `evalFunctional (xn n)` lies in `WeakDual.toStrongDual ⁻¹' closedBall 0 R`, which is
   sequentially compact in the weak-* topology by `WeakDual.isSeqCompact_closedBall`
   (separability of `E`); weak-* convergence is pointwise (`WeakDual.eval_continuous`), and the
   Riesz inverse of the weak-* limit is the weak limit: `⟪w, xn (φ k)⟫ → ⟪w, x⟫` for every `w`.
3. `exists_forall_tendsto_subseq`: every `ell : E →L[ℝ] ℝ` is `z ↦ ⟪(toDual).symm ell, z⟫`
   (`InnerProductSpace.toDual_symm_apply`), so the pairing statement is exactly the frozen
   conclusion.

P2 (`QW5W_Instances.lean`, 11 declarations). The concrete space is a separable Hilbert space, from
pinned instances only:

- `InnerProductSpace ℝ (Ambient a b)` — `WithLp.instProdInnerProductSpace`
  (`inner x y = ⟪fst,fst⟫ + ⟪snd,snd⟫`, `inner_ambient_eq`); hence `GraphSpace a b` by
  `Submodule.innerProductSpace` and `H a b` by `UniformSpace.Completion.innerProductSpace`;
- `CompleteSpace (H a b)` — `UniformSpace.Completion.completeSpace`;
- `TopologicalSpace.SeparableSpace (H a b)`: `volume.restrict (Ioo a b)` is `IsSeparable`
  (countably generated Borel σ-algebra + s-finite restriction), so `L²(Ω)` is second countable
  (needs the two `Fact` instances `1 ≤ 2` and `2 ≠ ∞` for the `Lp` exponent), so `Ambient a b` is
  separable through the continuous linear equivalence `WithLp.prodContinuousLinearEquiv 2 ℝ`, so
  every subspace is separable (`TopologicalSpace.IsSeparable.separableSpace`), so
  `H a b = completion` is separable by `DenseRange.separableSpace` applied to the dense embedding
  `toH` of the record's `QW5S2B_Space`.

P3 (`QW5W_Seq.lean`, 4 declarations). The frozen target, proved by P1 at the instances of P2:

    weakSeqCompact (a b : ℝ) : QW5.S2bClose.WeakSeqCompact a b :=
      fun xn ⟨R, hR⟩ => exists_forall_tendsto_subseq (E := H a b) xn R hR

plus the two witnesses of §6 below (`weakSeqCompact_nonvacuous`, `weakSeqCompact_witness`) and
`norm_neg_H`.

P4 (`QW5W_Min.lean`, 4 declarations). `existsUniqueMin K a b ell :=
QW5.S2bClose.existsUniqueMin_of_weakSeqCompact K a b ell (weakSeqCompact a b)` — the imported
direct method (coercivity, minimising sequence, extraction, minimality via the subgradient at fixed
`y`, uniqueness via `StrictConvexQ`), discharged. Witnesses: `coefOne` (`c = a0 = 1`),
`existsUniqueMin_witness` (`(0,1)`, zero functional), `instances_at_witness`.

The frozen plan's P2(c) "eps argument by density + boundedness" and P3 "dyadic simple functions"
branches were **not needed**: the pinned separability route of P2 replaced them. See DEPARTURES D1,
D2.

## 5. What the Lean build certifies

Build from source, one Lean process at a time, into an empty folder outside the repository
(`<out>` in the captures; the folder is not inside the repo and is not committed), the record's
`lake` build folder off `LEAN_PATH`,
`LEAN_NUM_THREADS=2`, `nice -n 10`.

- toolchain `4.34.0-rc2` (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`), Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`), quoted in
  `qw5wseq_build.out`.
- **15 imported record modules** compiled from source (the `QW5S2B_*` modules of `QW5_S2B_BUILD`,
  the `QW5C_*` closure modules of `QW5_S2B_CLOSE`, `S2b.FormB`, `SOB1.Pointwise`, `ELV1.Variation3`,
  `ELV1.FormB3`, `DRV1.Law`, `DRV1.Lattice`), then the lane's **4 modules** `QW5W_Hilbert`,
  `QW5W_Instances`, `QW5W_Seq`, `QW5W_Min` — **19/19 exit 0, 0 errors, 0 sorry warnings**.
- axiom audit by environment walk over the lane namespace (`qw5wseq_axioms.out`):
  **`QW5.Wseq`: 25 theorems, non-standard 0**; the imported `QW5.S2bClose`: 35 theorems,
  non-standard 0. Every one of the 60 printed axiom sets is exactly
  `[propext, Classical.choice, Quot.sound]`; `sorryAx` appears nowhere.
- source scan of the lane modules: **0** lines with `sorry / admit / axiom / native_decide / unsafe
  / implemented_by`.
- twins **5/5 fail on content**, controls **5/5 compile** (`qw5wseq_twins.out`).
- anchors: **15 imported sources, SHA-256 unchanged** before and after the build.
- peak child resident memory **3144.5 MiB**; the 19 per-module Lean wall times printed in the
  capture sum to 71 s (the whole recipe, including lake env startup and olean loading per module,
  took 1 m 51 s wall).
- the run ends `QW5_WSEQ BUILD OK`.

## 6. Numbers, each with its source

Every number below is read out of this lane's captures by `qw5w_numbers.py`; none is typed by hand.

| number | value | source |
|---|---|---|
| imported record modules compiled from source | 15 | `qw5wseq_build.out` |
| lane modules compiled from source | 4 | `qw5wseq_build.out` |
| errors over all 19 modules | 0 | `qw5wseq_build.out` |
| sorry warnings over all 19 modules | 0 | `qw5wseq_build.out` |
| forbidden-token source lines in lane modules | 0 | `qw5wseq_build.out` |
| theorems audited in `QW5.Wseq` | 25 | `qw5wseq_axioms.out`, `AUDIT` line |
| theorems audited in `QW5.S2bClose` (imported) | 35 | `qw5wseq_axioms.out`, `AUDIT` line |
| printed axiom sets / of which standard | 60 / 60 | `qw5wseq_axioms.out` |
| non-standard axiom sets | 0 | `qw5wseq_axioms.out` |
| twins failing as required | 5/5 | `qw5wseq_twins.out` |
| controls compiling as required | 5/5 | `qw5wseq_twins.out` |
| anchors unchanged | 15/15 | `qw5wseq_anchors.out` |
| peak child RSS | 3144.5 MiB | `qw5wseq_build.out` |
| Lean wall time, summed over the 19 modules | 71 s | `qw5wseq_build.out` |

The axiom audit's two numbers are theorem counts, not mathematical results. The audit walks
`.thmInfo` constants under each namespace: `QW5.Wseq`'s 25 = 21 named theorems + the two Prop-valued
`Fact` instances + the two equation lemmas Lean generates for the `def evalFunctional`
(`evalFunctional.eq_1`, `evalFunctional.congr_simp`). See DEPARTURES D7 for the imported count.

**Witnesses.** The hypothesis set of the frozen target is inhabited, not empty:

1. `weakSeqCompact_nonvacuous (a b) (x : H a b)`: a constant sequence is bounded and converges in
   every pairing (identity subsequence).
2. `weakSeqCompact_witness (x : H 0 1)`: the bounded sequence `n ↦ (if n even then x else -x)` in
   `H 0 1` alternates between `x` and `-x`; the exhibited extraction `n ↦ 2n` selects the constant
   subsequence at `x`, so every pairing converges to `ell x`. Its norm bound is proved through the
   record's isometry (`norm_neg_H`). This is an extraction on a sequence that does not converge,
   not merely an assertion that one exists.
3. `existsUniqueMin_witness` + `coefOne`: on `(0,1)` with the record coefficient `c = a0 = 1` and
   the zero functional, `Qfun - ell` has a unique minimiser (`∃! x, ∀ y, Qfun x - 0 ≤ Qfun y - 0`).
4. `instances_at_witness`: at `a = 0, b = 1` the admissible space is simultaneously an inner
   product space, complete, and separable — the three hypotheses the engine consumes.

## 7. Not claimed

- No gate word, no record file, no footing number: untouched. The lane word of §1 is a lane word,
  not a gate word; the parent writes gate words.
- Any statement about the ball/cube domain in `R^n`: not touched; the whole lane is the 1-D
  interval `(a,b)` of the record.
- Weak compactness of *bounded closed* sets in `H` (the non-sequential statement): true in a
  reflexive space but not needed and not proved here; only the sequential statement the record
  needs is proved.
- No new mathematics: every ingredient is a pinned-Mathlib theorem (see §3.1); the lane's content
  is the assembly and the two instance facts of §4 P2.
- The CLOSE lane's 41-theorem count is not contradicted or reproduced here (D7).
- Non-vacuity of the *space* `H a b` (that it is not a point for `a < b`) is not proved in this
  lane: what is proved is non-vacuity of the *statements* (`weakSeqCompact_nonvacuous`,
  `weakSeqCompact_witness`, `existsUniqueMin_witness`, `instances_at_witness`). The BUILD lane's
  `bumpCC`/`bumpCC_ne_zero` (`QW5S2B_Witness.lean`) give a non-zero test function and the graph map
  is a linear isometry, so `H a b` is non-trivial — but that implication is not formalized here.

## 8. Remaining open steps, named

1. Row S2b's `EXISTENCE+UNIQUENESS` word for the record: the Lean content is now unconditional;
   writing the gate word is the parent's, not this lane's.
2. The multi-dimensional (ball/cube) extension of the floor list stays where `QW5_S2B_BUILD` left
   it: NOT BUILT. The engine of `QW5W_Hilbert.lean` is dimension-free, but the separability
   instances are proved here for the 1-D interval only.
3. `WeakSeqCompact` for a general reflexive Banach space (Eberlein–Šmulian proper): still absent
   from the pinned Mathlib; this lane proves only the Hilbert case, which is what row S2b needs.
4. The `NormSMulClass`/`instNorm` instance diamond on `UniformSpace.Completion` (D3) is a Mathlib
   wart, not a lane result; if a future lane needs `norm_smul` on `H`, it must go through
   `emb_norm` as `norm_neg_H` does.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
