# QW5_WSEQ — DEPARTURES

Lane QW5_WSEQ, qwen_4_push wave 2026-12-12. Information only: adopts nothing, changes no gate
word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Each entry states what `FROZEN_CRITERIA.md` said, what the lane did instead, and whether any
statement, word or number changed. Nothing in `FROZEN_CRITERIA.md` §1–§2 changed: both frozen
targets are proved as stated, and the lane word is the frozen `WEAKSEQ PROVED + EXISTSUNIQUEMIN
CLOSED`.

## D1 — the ambient inner product was free; the frozen parallelogram route was not used

Frozen criteria §3 P2(a) planned to *put* an inner-product structure on `Ambient a b =
WithLp 2 (L²(Ω) × L²(Ω))` (by the parallelogram identity / Fréchet–von Neumann–Jordan). The pinned
tree already carries that exact instance, `WithLp.instProdInnerProductSpace`
(`Analysis/InnerProductSpace/ProdL2.lean:32`, `inner x y = ⟪fst,fst⟫ + ⟪snd,snd⟫`), so the lane
declares nothing and proves only what the instance gives (`inner_ambient_eq` records the formula).
`InnerProductSpace.ofNorm` (Fréchet–von Neumann–Jordan) was located (`OfNorm.lean:207`) and is not
used. No statement changed; the frozen target does not mention the instance.

## D2 — separability came from the pinned instance chain, not from dyadic simple functions

Frozen criteria §3 P3 held in reserve the "countable dense family of measurable sets / dyadic
simple functions → diagonal extraction → eps argument" route, to be used only if P2 failed. P2 did
not fail: `volume.restrict (Ioo a b)` is `IsSeparable`
(`MeasureTheory/Measure/SeparableMeasure.lean:382` from `CountablyGenerated ℝ` + the s-finite
restriction instance at `Typeclasses/SFinite.lean:75`), `Lp.SecondCountableTopology`
(`SeparableMeasure.lean:427`) makes `L²(Ω)` second countable, and separability propagates to the
product, to `WithLp 2`, to subspaces and to the completion. The dyadic construction was therefore
not written; no diagonal extraction over a countable test set appears in the lane.

## D3 — the witness W2 uses the ±x alternation instead of `(-1)^n • x`

Frozen criteria §1 W2 was written as `n ↦ (-1)^n • x`. Two pinned-Mathlib facts block that term on
`H a b`:

1. there is **no `NormSMulClass ℝ (H a b)` instance** (`synthInstanceFailed`), so `norm_smul` does
   not apply to `c • x` for a variable `c : ℝ` on `H a b`;
2. the term `‖y‖` on `H a b` elaborates to `UniformSpace.Completion.instNorm`, while `norm_neg`,
   `norm_zero`, `norm_smul` speak about `SeminormedAddGroup.toNorm` — see the `pp.all` trace, where
   `rw [norm_neg]` fails on the literal goal `‖-x‖ = ‖x‖` because the two `Norm` terms are not
   syntactically the same (an instance diamond inside the pinned `UniformSpace.Completion`).

The lane therefore uses the same content with a term that avoids scalar multiplication: the bounded
sequence `n ↦ (if Even n then x else -x)`, whose norm bound is proved through the record's own
isometry, `norm_neg_H : ‖(-x : H a b)‖ = ‖x‖` via `emb_norm`. W2's four frozen properties are kept:
bounded, not convergent, the extraction `n ↦ 2n` is exhibited, and the pairing limit is `ell x`.
No statement of §1 or §2 changed.

## D4 — the extraction is `n ↦ 2n`, with `Even (2 * n)` closed by `ring`/`omega`

Frozen W2 said "the subsequence along `n ↦ 2n`". That is exactly the extraction used
(`weakSeqCompact_witness`). `StrictMono (fun n : ℕ => 2 * n)` is closed by `dsimp only; omega`, and
`Even (2 * n)` by `⟨n, by ring⟩`; `(-1)^(2n) = 1` does not appear (D3).

## D5 — five twins, not the frozen four; none passed

Frozen criteria §4 B6 fixed four twin mutations and asked for a twin to fail *on the proof, not on
syntax*. The lane ships five, because the extra one is the natural fifth mutation and the frozen
fourth (`StrictMono φ` dropped) was worth keeping as an obligation:

| twin | mutation | result |
|---|---|---|
| `twin_drop_bounded` | the `∃ R, ∀ n, ‖xn n‖ ≤ R` hypothesis is dropped | fails: type mismatch at the partial application of the engine (`error: Type mismatch`, twin file line 16) |
| `twin_weak_bound` | the hypothesis is weakened to `‖xn n‖ ≤ R + n` | fails: the engine needs a uniform bound (`Application type mismatch`, line 21) |
| `twin_no_riesz` | the limit is claimed to be `0` instead of the Riesz vector | fails: `synthInstanceFailed`, line 21 (the conclusion no longer matches the engine's `ell x`) |
| `twin_no_fact` | the two `Fact` instances for the `Lp` exponent are removed from instance search | fails: `synthInstanceFailed` on `SecondCountableTopology (Lp ℝ 2 (μΩ a b))`, line 17 |
| `twin_strictmono_dropped` | the `StrictMono phi` conjunct is dropped from the conclusion | fails: `Type mismatch`, line 19 |

Controls: the five corresponding statements with the mutation undone all compile (`5/5`). No twin
passed, so `FROZEN_CRITERIA.md` §4 was not falsified.

## D6 — `twin_no_riesz` fails at instance search first, not at the pairing

`twin_no_riesz` reaches `synthInstanceFailed` before the intended type mismatch, because the
mutated conclusion forces an `H a b →L[ℝ] ℝ` application whose instance search is attempted first.
It still fails *inside the twin file* (criterion B5 satisfied) but the first error printed is an
instance failure, not the pairing mismatch; the file after that line does not compile either.

## D7 — theorem counts: `QW5.Wseq` 25, imported `QW5.S2bClose` 35 (the CLOSE lane reported 41)

The audit command walks `.thmInfo` constants under a namespace prefix. `QW5.Wseq`'s 25 is 21 named
theorems + the two Prop-valued `Fact` instances + the two equation lemmas generated for the `def
evalFunctional` (`evalFunctional.eq_1`, `evalFunctional.congr_simp`); structure-valued `def`s
(`coefOne`) are not counted. For the imported lane the count is 35
rather than `QW5_S2B_CLOSE`'s 41 because this lane's import closure reaches `QW5C_Min` (and through
it `QW5C_WLSC`, `QW5C_Poincare`, `QW5C_Mid`) but not `QW5C_Witness`, whose six theorems are
therefore outside this environment. No number of the CLOSE lane is contradicted: its 41 is a count
over its own larger import closure, and it is not reproduced here.

## D8 — the lane adds exactly three things to the typeclass environment

`instance : Fact (1 ≤ (2 : ENNReal))`, `instance : Fact ((2 : ENNReal) ≠ ∞)` and
`instance separableSpace_H (a b : ℝ) : TopologicalSpace.SeparableSpace (H a b)`. The first two are
environment-wide instances for a concrete numeral (they are what `Lp.SecondCountableTopology`
requires and the pin does not install); the third could not be avoided because no instance
`SeparableSpace (UniformSpace.Completion _)` exists in the pin. Everything else the lane needs is
found by instance search from the pinned tree. The report states this openly because global
instance additions are invisible in the ledger otherwise.

## D9 — two runs of the same recipe printed different peak RSS; the committed capture is the later run

The full build was run twice with the identical recipe. Both printed `QW5_WSEQ BUILD OK`, 19/19
modules exit 0, 0 errors, 0 sorry, 5/5 twins fail, 5/5 controls compile, 15/15 anchors unchanged.
Peak child RSS was 3145.9 MiB on the first run and 3144.5 MiB on the second; per-module wall times
also move by a second or two. The committed captures (`qw5wseq_build.out`, and the JSON read from
it) are the **second** run's. No number other than the build statistics differs; no Lean statement,
no axiom set, no twin/control verdict differs.

## D10 — `weakSeqCompact` is proved for every `a b : ℝ`, including `a ≥ b`, with no case split

The frozen target quantifies over all `a b : ℝ` and the proof is uniform in them: for `a ≥ b` the
domain `Ω = Ioo a b` is empty, `L²(Ω)` is a subsingleton, `H a b` is a point, and the instances
still hold (a zero measure is s-finite and separable), so the extraction statement is trivially
satisfied by the same term. This is not a weakening (the frozen quantifier is unchanged) and it is
not a loophole: the substantive case `a < b` is carried by the same proof term, with no hypothesis
about `a b` anywhere in the lane.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
