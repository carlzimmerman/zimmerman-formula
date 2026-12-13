# QW5_WSEQ — FROZEN CRITERIA (row S2b: the last residual, `WeakSeqCompact`)

Lane QW5_WSEQ, qwen_4_push wave 2026-12-12. Information only: this lane adopts nothing,
writes no gate word for the record, edits no record file, and renames no imported statement.
kappa = 1/2, the share 5.41 and L* stay FITTED. Footings (canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2) are never pooled; this lane is pure functional analysis on the
static AQUAL sector and prints no footing number at all.

This file is committed ALONE, before any script, Lean module, number or build output exists in
this folder. Afterwards it is not edited; anything that departs from it goes to `DEPARTURES.md`.

## 0. Provenance of the question

`QW5_S2B_CLOSE` (commit `ea58fb92c4`, criteria `4ba9ff6d80`) reduced row S2b's
existence+uniqueness to exactly one unproved statement, `QW5.S2bClose.WeakSeqCompact a b`,
declared in `QW5_S2B_CLOSE/QW5C_Min.lean` as

```lean
def WeakSeqCompact (a b : ℝ) : Prop :=
  ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
    ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ ell : H a b →L[ℝ] ℝ,
        Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x))
```

with `H a b := UniformSpace.Completion (GraphSpace a b)`, `GraphSpace a b` the `ℝ`-span of the
graph image `u ↦ (u, u')` of `C_c^∞((a,b))` in `WithLp 2 (L²(Ω) × L²(Ω))`,
`Ω = Ioo a b`, `μΩ = volume.restrict (Ioo a b)` (`QW5_S2B_BUILD/QW5S2B_Space.lean`, commit
`45bb388021`). `existsUniqueMin_of_weakSeqCompact` (same lane) proves
`ExistsUniqueMin K a b ell` from it, for every `K : SOB1.Coef`, `a b : ℝ`, `ell`.

The question is frozen as: **prove `WeakSeqCompact a b` for every `a b : ℝ`, verbatim, and then
close `ExistsUniqueMin` unconditionally by applying the imported theorem.**

## 1. Frozen target statements (names may not change; statements may not weaken)

T1  `QW5.Wseq.weakSeqCompact (a b : ℝ) : QW5.S2bClose.WeakSeqCompact a b`
T2  `QW5.Wseq.existsUniqueMin (K : SOB1.Coef) (a b : ℝ) (ell : H a b →L[ℝ] ℝ) :
      QW5.S2bBuild.ExistsUniqueMin K a b ell`

Both are frozen. T1's type must be the imported `def` applied to `a b` — not a re-declaration of
a similar-looking predicate, not an added hypothesis, not a restricted quantifier. T2 must be
obtained from the imported `existsUniqueMin_of_weakSeqCompact`, with T1 as its only input.

Also frozen, as the *witness set* (a witness for every hypothesis set this lane consumes):
W1 a term of the instances the proof needs, at the frozen instance parameters `a = 0, b = 1`
(`TopologicalSpace.SeparableSpace (H 0 1)` and the inner-product/complete-space structure on
`H 0 1`), i.e. the proof must be *instantiable*, not merely schematic;
W2 `weakSeqCompact_witness`: for `a = 0, b = 1` and a non-zero `x : H 0 1`, the alternating
sequence `n ↦ (-1)^n • x` is bounded, and the subsequence along `n ↦ 2n` converges in every
duality pairing to `x` (an explicitly exhibited extraction, so the definition is non-vacuous on
a non-constant sequence);
W3 `weakSeqCompact_nonvacuous` (already PROVED in `QW5C_Min.lean`) is carried unchanged and
reproved in this lane's namespace against T1's statement.

## 2. Frozen outcomes and the exact words

- **WEAKSEQ PROVED + EXISTSUNIQUEMIN CLOSED** — iff T1 and T2 compile with zero errors,
  zero `sorry`, and every axiom set of every theorem under `QW5.Wseq` is exactly
  `[propext, Classical.choice, Quot.sound]` (non-standard count 0), and the imported anchors
  are unchanged.
- **PROVED MODULO one named Mathlib lemma (exact)** — iff exactly one statement remains unproved
  in this lane, it is a `def ... : Prop` (never an `axiom`), its full Lean text is printed in
  `REPORT.md`, and T1 is derived from it.
- **REDUCED (architecture + minimal gap)** — iff the architecture is complete and the gap is
  named lemma-by-lemma with its signature, and no single named `Prop` suffices.
- **NOT EVALUATED** / **OPEN (step)** — if the build does not run, or a step is left unproved
  without a named gap. A negative result is a deliverable; an invented PASS is the fatal error.

No fourth outcome is available and no word may be upgraded: if T1 is proved but T2 is not, the
word is "WEAKSEQ PROVED, EXISTSUNIQUEMIN OPEN (step)" and vice versa.

## 3. The frozen proof plan (what the lane intends; departures reported in DEPARTURES.md)

P1  Inventory the pinned Mathlib (`fable_independent_2026/lean_2026`, toolchain
    leanprover/lean4:v4.34.0-rc2, Mathlib rev `85e3a25e006c35636f0e53b0e9296caca2685bc0` from
    `lake-manifest.json`) for: Banach–Alaoglu, sequential Banach–Alaoglu, weak/weak-* topology
    on a normed space, Eberlein–Šmulian, reflexivity, `WeakDual`, `IsSeqCompact`,
    Fréchet–Riesz duality, separability of `Lp`. Every claim carries `file:line`. Read the
    pinned sources; do not assume any API from another Mathlib version.
P2  Hilbert-space route for the concrete space, using only what P1 finds:
    (a) `H a b` is a complete inner product space (`UniformSpace.Completion.innerProductSpace`
        on top of `Submodule.innerProductSpace` for `GraphSpace a b ⊆ Ambient a b`);
    (b) `H a b` is separable (from second countability of `L²(Ω)` via `IsSeparable μΩ`,
        `Lp.SecondCountableTopology`), hence its dual ball is sequentially weak-* compact
        (`WeakDual.isSeqCompact_closedBall`) and metrizable;
    (c) Fréchet–Riesz (`InnerProductSpace.toDual`) turns the weak-* limit of the evaluation
        functionals `z ↦ ⟪z, xn n⟫` into an element `x` with `⟪z, xn (φ k)⟫ → ⟪z, x⟫` for every
        `z`, which gives `ell (xn (φ k)) → ell x` for every `ell : H →L[ℝ] ℝ`.
P3  Only if P2 fails: the elementary route — countable dense family in `L²(Ioo a b)` (dyadic
    simple functions), diagonal extraction over that family by Bolzano–Weierstrass in `ℝ`,
    then the eps-argument for density plus boundedness. Any use of it is a DEPARTURE from P2
    and must be reported as such.
P4  T2 from T1 through the imported theorem; no second residual is allowed to appear.

## 4. Build and audit protocol (frozen)

B1  Build from source, one Lean process at a time, into an empty folder OUTSIDE the repository;
    the record's own lake build folder is removed from `LEAN_PATH`; `LEAN_NUM_THREADS=2`;
    `nice -n 10`; toolchain and Mathlib rev as in P1; peak child RSS reported in MiB.
B2  Every lane module compiles with exit 0; zero errors; zero `sorry` warnings; zero source
    lines matching `sorry|admit|native_decide|implemented_by` (outside comments) or starting a
    declaration with `axiom|unsafe`.
B3  Axiom audit by environment walk over the whole lane namespace plus `#print axioms` on every
    named theorem: every set exactly `[propext, Classical.choice, Quot.sound]`; non-standard 0;
    `sorryAx` never appears.
B4  Anchors: SHA-256 of every imported source in the import closure, before = after.
B5  Twins: each twin is a copy of a lane module with one *semantic* mutation, must FAIL to
    compile with an error inside the twin file (not an import error). Controls: the same file
    with the mutation undone must compile with exit 0. A twin that passes falsifies these
    criteria and must be reported in `DEPARTURES.md` as such.
B6  Frozen twin mutations (one twin each, minimum 4): (i) T1 with the boundedness hypothesis
    weakened to `∃ R, ∀ n, ‖xn n‖ ≤ R` dropped (sequence unbounded ⇒ the extraction claim false
    for a scaled sequence — the twin must fail on the proof, not on syntax); (ii) the
    Riesz representation step replaced by its converse direction; (iii) the separability input
    replaced by an instance that does not exist for `H`; (iv) the subsequence `StrictMono φ`
    weakened to an arbitrary `φ : ℕ → ℕ` (proof must fail).
B7  No absolute repo paths inside committed outputs; path fix-ups are separate commits.
B8  The run ends with the line `QW5_WSEQ BUILD OK` only if B2–B5 all hold.

## 5. Honesty rules

H1  No network. No fabricated numbers: any number in `REPORT.md` is read out of a capture by a
    committed script; build statistics are printed by the build script.
H2  `_scratch/` stays untracked and is never committed.
H3  Never rewrite history, never delete a file, never touch a sibling lane, never `git add -A`;
    commits are pathspec-only, after `git diff --cached --name-status`.
H4  If a step needs an API that the pinned Mathlib does not have, the lane says so with the exact
    missing statement's Lean text and the `file:line` of the nearest available lemma.
H5  Words used are only those of §2 and of the shared brief.

Every deliverable of this lane ends with the termination line, verbatim:

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
