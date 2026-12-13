# QW5_S2B_CLOSE — FROZEN CRITERIA (row S2b: close the five exact statements)

Lane QW5_S2B_CLOSE, qwen_4_push wave 2026-12-12. Repo branch `main`, public.
This file is committed ALONE before any Lean module, script or captured output exists in the
lane folder, and it is not edited afterwards. Every departure from this text is recorded in
`DEPARTURES.md` with the Lean certificate that forces it.

Information only: the lane adopts nothing, writes no gate word for the record, and edits no
record file. kappa = 1/2, the share 5.41 and L* are FITTED. Footings are never pooled
(canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2); this lane is pure mathematics on
the static AQUAL sector and prints no footing number at all.

## 1. The frozen question

Lane QW5_S2B_BUILD built the weak space in Lean (`H a b := UniformSpace.Completion (GraphSpace a b)`
of `C_c^inf((a,b))` under the graph norm) and sharpened row S2b's floor to five exact statements,
each a `def ... : Prop` in `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Floor.lean`:
`MidpointGap`, `StrictConvexQ`, `WLSC`, `PoincareTest`, `ExistsUniqueMin`.

Frozen question. Prove those five statements, in that space, **verbatim as stated**, in the
pinned toolchain (Lean 4.34.0-rc2, Mathlib `85e3a25e006c`), each axiom-clean, in dependency
order (midpoint gap -> Poincare on `H` -> gradient injectivity -> strict convexity; subgradient
-> lower semicontinuity; all of the above -> the direct method). Every statement is frozen
UNCONDITIONALLY in `a` and `b`: the proof splits on `a < b` (the substantive case) and `a >= b`
(where `Omega = Ioo a b = empty` and both sides vanish) but no statement may be weakened to
`a < b`.

If one step resists, it is left as exactly ONE named residual with its printed signature, and
everything it unblocks is listed with it. The residual nominated in advance by this file is
`WeakSeqCompact a b` (section 5). No other residual may be substituted for it; if a *different*
step resists, the lane word is `REDUCED` and that step is named in `REPORT.md`.

## 2. Frozen objects (imported, never edited)

The lane imports, read-only, the wave-5 modules of `QW5_S2B_BUILD/` and the record modules they
reach. The following definitions are frozen by *import*, not by this file, and are not redefined,
renamed or refactored here:

- `QW5.S2bBuild.μΩ`, `SmoothCC`, `Ambient`, `graphFun`, `GraphSpace`, `H`, `emb`, `incl`, `grad`,
  `norm_sq_decomp`, `has_weak_deriv`, `incl_coe`, `grad_coe`, `grad_graphFun`, `incl_graphFun`,
  `dense_range_graphFun`, `lp_norm_sq`  — `QW5S2B_Space.lean`;
- `QW5.S2bBuild.phi`, `phi_pos`, `phi_eq_zero_iff`, `phi_le_sq`, `phi_ge_quad`, `phi_split`,
  `phi_midpoint_identity`, `phi_strict_midpoint` — `QW5S2B_Phi.lean`;
- `QW5.S2bBuild.Qfun`, `phidens`, `integrable_Pf_grad`, `Qfun_nonneg`, `Qfun_le`,
  `Qfun_coercive` — `QW5S2B_Energy.lean`;
- `QW5.S2bBuild.abs_le_integral_deriv`, `PoincareCC`, `isFiniteMeasure_μΩ` — `QW5S2B_Poincare.lean`;
- `Spine4.S2b.formB_midpoint_gap`, `formB_bregman_lower`, `formB_flux_lower`,
  `formB_bregman_two_sided` — record module `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean`,
  compiled from source in this lane's build with standard axioms (the record's pointwise engine;
  its frozen *factored* coercivity form is not used anywhere in this lane, D1 of QW5_S2B_BUILD).

`Qfun`, `phidens`, `phi` are used exactly as the BUILD lane defines them: no outer exponent, no
quadratic replacement, no dropped factor.

## 3. The five frozen statements, quoted verbatim

Taken character for character from `QW5_S2B_BUILD/QW5S2B_Floor.lean` (namespace
`QW5.S2bBuild`). This lane's theorems are stated with these very types, applied:

```lean
def MidpointGap (K : SOB1.Coef) (a b : ℝ) : Prop :=
  ∀ x y : H a b,
    (K.c / K.a0 ^ 2) * phidens K (x - y) ≤
      (Qfun K x + Qfun K y) / 2 - Qfun K ((1 / 2 : ℝ) • (x + y))

def StrictConvexQ (K : SOB1.Coef) (a b : ℝ) : Prop :=
  ∀ x y : H a b, x ≠ y → Qfun K ((1 / 2 : ℝ) • (x + y)) < (Qfun K x + Qfun K y) / 2

def WLSC (K : SOB1.Coef) (a b : ℝ) : Prop :=
  ∀ (x : H a b) (xn : ℕ → H a b),
    (∀ ell : H a b →L[ℝ] ℝ, Tendsto (fun n => ell (xn n)) atTop (𝓝 (ell x))) →
      Qfun K x ≤ liminf (fun n => Qfun K (xn n)) atTop

def PoincareTest (a b : ℝ) : Prop :=
  ∀ u : SmoothCC a b,
    (∫ x, u.1 x ^ 2 ∂(μΩ a b)) ≤ (b - a) ^ 2 * ∫ x, deriv u.1 x ^ 2 ∂(μΩ a b)

def ExistsUniqueMin (K : SOB1.Coef) (a b : ℝ) (ell : H a b →L[ℝ] ℝ) : Prop :=
  ∃! x : H a b, ∀ y : H a b, Qfun K x - ell x ≤ Qfun K y - ell y
```

The lane proves, in its own namespace `QW5.S2bClose`:

```lean
theorem midpointGap (K : SOB1.Coef) (a b : ℝ) : MidpointGap K a b
theorem poincareTest (a b : ℝ) : PoincareTest a b
theorem strictConvexQ (K : SOB1.Coef) (a b : ℝ) : StrictConvexQ K a b
theorem wlsc (K : SOB1.Coef) (a b : ℝ) : WLSC K a b
theorem existsUniqueMin_of_weakSeqCompact (K : SOB1.Coef) (a b : ℝ) (ell : H a b →L[ℝ] ℝ)
    (h : WeakSeqCompact a b) : ExistsUniqueMin K a b ell
```

where the types are the imported `def`s. A statement is `PROVED` iff such a theorem exists with
that exact type, axiom-clean. `ExistsUniqueMin` itself (unconditional) is `PROVED` only if a
theorem `theorem existsUniqueMin (K : SOB1.Coef) (a b : ℝ) (ell : H a b →L[ℝ] ℝ) :
ExistsUniqueMin K a b ell` exists; it is not claimed otherwise.

Frozen proof obligations inside the above (these are what the words rest on, and each is printed
with its Lean name in `REPORT.md`):

- the a.e. coefficient equalities `grad (x - y) = grad x - grad y` and
  `grad ((x+y)/2) = (grad x + grad y)/2` are carried by `Lp.coeFn_sub/add/smul` on the completion
  (`incl`, `grad` are continuous linear maps, so linearity is exact in `H`, pointwise only a.e.);
- `poincare_H : ||incl x||^2 <= (b - a)^2 * ||grad x||^2` on `H`, by density from `PoincareTest`;
- `grad_injective : grad x = 0 -> x = 0`, from `poincare_H` and `norm_sq_decomp`;
- `phidens_pos : x != 0 -> 0 < phidens K x`, from `phi_pos`/`phi_eq_zero_iff` and non-degeneracy
  of a non-zero `L^2` element;
- the subgradient functional `subgradFun K y : H ->L[ℝ] R`, `z |-> integral (Df (grad y)) * grad z`,
  with `Qfun_subgrad : Qfun K z >= Qfun K y + subgradFun K y (z - y)`, proved by integrating the
  record's `Pf_subgrad`; `WLSC` then follows from the identity
  `Qfun K x = sup_y (Qfun K y + subgradFun K y (x - y))` with no weak compactness input;
- `weakSeqCompact_direct_method`: coercivity (F4b) + `poincare_H` give a bounded minimising
  sequence; `WeakSeqCompact` extracts the weakly convergent subsequence; `WLSC` makes the limit
  minimal; `StrictConvexQ` makes it unique.

## 4. Frozen claims and the words they earn

Each of the five claims is printed with the word that holds if and only if the Lean build holds it
with axioms exactly `[propext, Classical.choice, Quot.sound]`, zero `sorry`/`sorryAx`,
non-standard axioms 0.

| claim | word on success |
|---|---|
| `MidpointGap` | **PROVED** |
| `PoincareTest` (and the `H`-level consequence) | **PROVED** |
| `StrictConvexQ` | **PROVED** |
| `WLSC` | **PROVED** |
| `ExistsUniqueMin` | **PROVED** if unconditional; otherwise **PROVED MODULO `WeakSeqCompact a b`** with the implication theorem proved |

Words for a claim that resists: `OPEN (<exact named step>)`; a claim refuted in Lean:
`STATEMENT FALSE` with the counterexample. No item may borrow another's word.

## 5. The one nominated residual (fixed here, before the work)

If the direct method cannot be closed without a compactness input, the single residual is exactly

```lean
def WeakSeqCompact (a b : ℝ) : Prop :=
  ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
    ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ ell : H a b →L[ℝ] ℝ,
        Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x))
```

— the sequential Banach–Alaoglu / Eberlein–Smulian statement for `H a b`: every bounded sequence
in the admissible space has a subsequence that converges in the duality pairing against every
continuous linear functional. It is stated as a `def ... : Prop` with no proof, never as an
`axiom`. Its witness obligations (non-vacuity): a constant sequence is bounded and converges,
which this lane exhibits; `WeakSeqCompact` is not a statement about the empty space.

Frozen note on its truth (not a claim of this lane, printed in `REPORT.md` and `SOURCES.md`):
`emb : H ->L Ambient` is a linear isometry (`emb_norm`, PROVED in QW5_S2B_BUILD) with complete
image, hence `H` is isometric to a closed subspace of the Hilbert space `Ambient = WithLp 2
(L^2 x L^2)`; a closed subspace of a Hilbert space is reflexive and a bounded sequence in a
reflexive space has a weakly convergent subsequence. This is the standard theorem the residual
names; it is not available in the pinned Mathlib, which is why it is named and not proved.

Everything the residual unblocks, listed with it in `REPORT.md`:
`ExistsUniqueMin` (hence row S2b's existence+uniqueness), and through it the direct method for
`J = Q - ell`, the minimiser identity `Q x - ell x = inf`, and row S2b's `EXISTENCE+UNIQUENESS`
word; nothing else in this lane depends on it.

## 6. Frozen lane word

- `EXISTENCE+UNIQUENESS PROVED (scope)` iff all five statements are proved unconditionally;
- `PROVED MODULO one named step (exact)` iff four of the five are proved verbatim and the fifth,
  `ExistsUniqueMin`, is proved from exactly `WeakSeqCompact a b` (the implication theorem
  `existsUniqueMin_of_weakSeqCompact` proved, the residual printed, the witness obligations met);
- `REDUCED (which steps closed, which one remains)` otherwise, with the closed steps listed.

No fourth word exists. A negative result is a deliverable.

## 7. Frozen failure rules

1. A statement that fails in Lean is printed OPEN with the exact failing step; it is never
   weakened, renamed or refactored. Corrected forms go to `DEPARTURES.md`, each with a Lean
   counterexample or error capture.
2. No `sorry`, `admit`, `axiom`, `native_decide`, `implemented_by`, `unsafe` in any lane module.
   `#print axioms` over every theorem under the lane namespace; standard axioms only.
3. No vacuous hypotheses: every hypothesis set is witnessed by a concrete Lean term
   (`bumpCC` non-zero in `SmoothCC`, an instantiated `SOB1.Coef`, an instantiated `ell`, a
   bounded sequence for `WeakSeqCompact`).
4. No fabricated numbers. Every number in `REPORT.md` comes from a rerunnable script or a captured
   Lean output in the lane folder.
5. No absolute paths in committed files; scratch stays in `_scratch/` and is not committed.
6. Twins FAIL on content (non-zero exit with an error inside the twin file, not an import error);
   controls COMPILE (exit 0). A twin that passes voids the corresponding claim and is reported in
   `DEPARTURES.md`.
7. Build from source into an empty folder OUTSIDE the repository, one Lean process at a time, with
   the record's own lake build folder OFF `LEAN_PATH`; report peak child RSS.
8. Footings never pooled; no footing number is printed.
9. No network. No edits outside this lane folder. Never rewrite history; never delete a file.

## 8. Frozen twins and controls

Five twins, each the nearest mutation of a frozen claim, each with its control (the frozen
statement, proved):

- **T1** — `MidpointGap` with the exact-density coefficient deleted:
  `phidens K (x - y) <= (Qfun K x + Qfun K y)/2 - Qfun K ((1/2) • (x + y))`. False for
  `K.c / K.a0^2 < 1`; must FAIL.
- **T2** — `StrictConvexQ` with the midpoint inequality reversed:
  `(Qfun K x + Qfun K y)/2 < Qfun K ((1/2) • (x + y))`. False; must FAIL.
- **T3** — `WLSC` with the inequality reversed: `liminf Qfun (xn) <= Qfun x`. False; must FAIL.
- **T4** — `PoincareTest` with the constant `(b - a)^2` replaced by `(b - a) / 2`. False; must FAIL.
- **T5** — `ExistsUniqueMin` claimed WITHOUT the `WeakSeqCompact` hypothesis. Not provable in this
  lane's context; must FAIL (this is the twin that shows the residual is used).

## 9. Frozen build recipe

`python3 build_qw5s2b_close.py <empty folder outside the repository>` copies the
`QW5_S2B_BUILD` / `SLP1_radial_slip` pattern with `REPO` depth three levels up: it walks the
import closure of the lane's `QW5C_*.lean` modules, compiles every record and BUILD module from
source with the record's lake build folder off `LEAN_PATH`, then the lane modules, then the axiom
audit over the lane namespace, then twins (must fail) and controls (must compile), then SHA-256
anchors of every imported source in the closure before and after. Exit 0 and the line
`QW5_S2B_CLOSE BUILD OK` only if all hold. Peak child resident memory is captured with
`resource`/`ru_maxrss`, one Lean process at a time, `nice -n 10`, `LEAN_NUM_THREADS=2`.

## 10. Frozen reporting

`REPORT.md` prints: the lane word, per-statement words with Lean names, the exact statements, the
residual if any (signature printed) with everything it unblocks, every hypothesis set, the
numbers with their source file, the first kill if one fired, the remaining open steps named, peak
RSS, toolchain and Mathlib revision. `SOURCES.md` lists every record file read with its commit pin
(or untracked status and SHA-256). `DEPARTURES.md` carries D1..Dn. `QW5_S2B_CLOSE_results.json`
carries the machine-readable summary.

Every committed file of this lane ends with, verbatim:

    qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
    pooled; adopts nothing; changes no gate word.
