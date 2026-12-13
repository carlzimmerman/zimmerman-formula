# QW5_S2B_CLOSE — REPORT (row S2b: the five exact statements, four closed and one named step)

Lane QW5_S2B_CLOSE, qwen_4_push wave 2026-12-12. Information only: this lane adopts nothing,
writes no gate word for the record, and edits no record file. kappa = 1/2, the share 5.41 and L*
stay FITTED. Footings (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never
pooled; this lane is pure mathematics on the static AQUAL sector and prints no footing number at
all.

Criteria: `FROZEN_CRITERIA.md`, committed ALONE first as `4ba9ff6d80`, not edited afterwards.
Build: `build_qw5s2b_close.py`; captures `qw5_s2b_close_build.out`, `qw5_s2b_close_axioms.out`,
`qw5_s2b_close_statements.out`, `qw5_s2b_close_twins.out`, `qw5_s2b_close_anchors.out`; numbers
`qw5c_numbers.py` -> `QW5_S2B_CLOSE_results.json`.

## 1. Verdict — lane word

**PROVED MODULO one named step (exact).**

Four of the five statements frozen in `QW5_S2B_BUILD/QW5S2B_Floor.lean` are proved, verbatim and
unconditional in `a` and `b`:

    MidpointGap      PROVED
    PoincareTest     PROVED
    StrictConvexQ    PROVED
    WLSC             PROVED

The fifth, `ExistsUniqueMin`, is proved from exactly one named residual, `WeakSeqCompact a b`
(sequential Banach–Alaoglu for `H a b`), which is stated as a `def ... : Prop` — never as an
axiom. The implication `existsUniqueMin_of_weakSeqCompact` is proved: the direct method is
carried out in full (coercivity, minimising sequence, boundedness, extraction, minimality,
uniqueness) and the residual is consumed only at the single extraction step. Row S2b's
existence+uniqueness therefore now stands on one standard theorem about Hilbert spaces that the
pinned Mathlib does not contain, instead of the five statements of the wave-5 floor.

No frozen statement was refuted, weakened or renamed. `FROZEN_CRITERIA.md` §3's theorem names are
exactly the names proved, and the printed signatures in `qw5_s2b_close_statements.out` show each
one applied to the imported frozen `def`:

    QW5.S2bClose.midpointGap (K : SOB1.Coef) (a b : ℝ) : QW5.S2bBuild.MidpointGap K a b
    QW5.S2bClose.poincareTest (a b : ℝ) : QW5.S2bBuild.PoincareTest a b
    QW5.S2bClose.strictConvexQ (K : SOB1.Coef) (a b : ℝ) : QW5.S2bBuild.StrictConvexQ K a b
    QW5.S2bClose.wlsc (K : SOB1.Coef) (a b : ℝ) : QW5.S2bBuild.WLSC K a b
    QW5.S2bClose.existsUniqueMin_of_weakSeqCompact (K : SOB1.Coef) (a b : ℝ)
      (ell : QW5.S2bBuild.H a b →L[ℝ] ℝ) (h : QW5.S2bClose.WeakSeqCompact a b) :
      QW5.S2bBuild.ExistsUniqueMin K a b ell

## 2. Per-statement words

| frozen statement | word | Lean name(s) |
|---|---|---|
| `MidpointGap K a b` | **PROVED** | `midpointGap`; engine `formB_midpoint_gap_real` (record `Spine4.S2b.formB_bregman_lower` at `E = R`); coefficient equalities `grad_sub_coeFn`, `grad_mid_coeFn` |
| `PoincareTest a b` | **PROVED** | `poincareTest`; Cauchy–Schwarz `cauchy_schwarz_interval`; engine `abs_le_integral_deriv` (BUILD lane) |
| on `H`: `‖incl x‖^2 ≤ (b-a)^2 ‖grad x‖^2` | **PROVED** | `poincare_H` (+ unsquared `poincare_H_le` for `a ≤ b`) |
| `grad x = 0 → x = 0` | **PROVED** | `grad_injective` |
| `StrictConvexQ K a b` | **PROVED** | `strictConvexQ`; input `phidens_pos` |
| `WLSC K a b` | **PROVED** | `wlsc`; subgradient `Qfun_subgrad`, `subgradFun`, `DfLp`; boundedness `exists_norm_bound_of_pairing` (Banach–Steinhaus) |
| `ExistsUniqueMin K a b ell` | **PROVED MODULO `WeakSeqCompact a b`** | `existsUniqueMin_of_weakSeqCompact`; coercivity `Jfun_coercive`; degeneracy `lp_norm_eq_zero_of_measure_zero` |
| `WeakSeqCompact a b` itself | **OPEN (the named residual)** | `WeakSeqCompact`, a `def ... : Prop`, no proof, no axiom |

## 3. The one named residual

```lean
def WeakSeqCompact (a b : ℝ) : Prop :=
  ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
    ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ ell : H a b →L[ℝ] ℝ,
        Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x))
```

— every bounded sequence in the admissible space has a subsequence converging in the duality
pairing against every continuous linear functional. It is a statement, not an assumption: it
carries no proof, and it is never an `axiom`, so it cannot be consumed silently by anything else
in the record.

**Everything it unblocks, listed with it:**

1. `ExistsUniqueMin K a b ell` for every `K : SOB1.Coef` and every `ell : H a b →L[ℝ] ℝ`
   (the conditional theorem `existsUniqueMin_of_weakSeqCompact` is proved);
2. through it, row S2b's `EXISTENCE+UNIQUENESS` word for the record's exact energy on the 1-D
   interval;
3. the direct-method conclusion `Qfun K x - ell x = sInf (range (Qfun K - ell))` and the
   minimiser identity.

Nothing else in this lane depends on it: `MidpointGap`, `PoincareTest`, `StrictConvexQ` and
`WLSC` are unconditional (their `#print axioms` lines are the standard triple and none of them
mentions the residual).

**Why it is true, and why it is not proved here** (`DEPARTURES.md` D3). `emb : H →L Ambient` is a
linear isometry with complete image (`emb_norm`, PROVED in `QW5_S2B_BUILD`), so `H` is isometric
to a closed subspace of the Hilbert space `Ambient = WithLp 2 (L^2 × L^2)`. A closed subspace of a
Hilbert space is reflexive, and in a reflexive space every bounded sequence has a weakly
convergent subsequence (Eberlein–Šmulian). The pinned Mathlib contains Banach–Steinhaus
(`banach_steinhaus`, used by this lane) and Banach–Alaoglu for the weak dual, but no weak
topology on a reflexive Banach space and no Eberlein–Šmulian theorem, so the statement is named
rather than proved. It is the standard theorem, not a substitute for one.

## 4. The proofs, one line each

- **`MidpointGap`.** `Spine4.S2b.formB_bregman_lower` is applied at `E = R` in the two directions
  `±(grad x - grad y)/2` around the midpoint `grad ((x+y)/2)`; averaging kills the two
  `inner (Df p) (±d)` terms exactly (they are opposite), and `(‖d‖/2)^3/(a0 + ‖d‖/2)` is the
  exact density `phi a0 (‖grad x - grad y‖/4)`. Integrating over `Omega` uses
  `grad ((x+y)/2) = (grad x + grad y)/2` and `grad (x - y) = grad x - grad y` exactly (both are
  continuous linear maps on `H`), realized pointwise a.e. by `Lp.coeFn_smul`/`Lp.coeFn_add`/
  `Lp.coeFn_sub`, and `integral_mono_ae` against `integrable_Pf_grad`.
- **`PoincareTest`.** `abs_le_integral_deriv` (BUILD engine) gives `|u x| ≤ ∫ |u'| =: I` on
  `Omega`; squaring and integrating gives `∫ u^2 ≤ (b-a) I^2`; Cauchy–Schwarz in `L^2` (via
  `abs_real_inner_le_norm` on the constant `1` and `|u'|`, with `lp_norm_sq`) gives
  `I^2 ≤ (b-a) ∫ |u'|^2`; and `|u'|^2 = (u')^2` a.e. For `a ≥ b`, `Omega = ∅` and both sides
  vanish (`Set.Ioo_eq_empty`, `Measure.restrict_empty`, `integral_zero_measure`).
- **`poincare_H`.** The set where the inequality holds is closed (both sides continuous in `x`),
  and it contains the dense graph image by the test-level inequality transported through
  `incl_graphFun`, `grad_graphFun` and `lp_norm_sq_toLp`; `Completion.induction_on` closes it.
- **`grad_injective`.** `‖x‖^2 = ‖incl x‖^2 + ‖grad x‖^2` and `‖incl x‖^2 ≤ (b-a)^2 ‖grad x‖^2`
  with `grad x = 0` give `‖x‖ = 0`.
- **`phidens_pos`.** A non-zero `x` has `grad x ≠ 0`; a non-zero `L^2` element has positive
  `L^2` norm, hence its support has positive measure (`integral_pos_iff_support_of_nonneg_ae`),
  and `phi a0 (|g|/4) = 0 ↔ g = 0` pointwise (`phi_eq_zero_iff`), so the exact-density integral
  is strictly positive.
- **`StrictConvexQ`.** `MidpointGap` plus `0 < (c/a0^2) * phidens K (x - y)` for `x ≠ y`.
- **`WLSC`.** `Qfun_subgrad`: the record's pointwise `Pf_subgrad` integrates against the
  `L^2` subgradient profile `Df (grad y)`, giving `Qfun z ≥ Qfun y + subgradFun y (z - y)` with
  `subgradFun y = ⟪DfLp y, grad ·⟫` a genuine continuous linear functional. For a sequence
  converging in the pairing, every term `Qfun y + subgradFun y (x - y)` is a limit of eventual
  lower bounds, so `Qfun x = sup_y (...)` is a lower bound of the liminf: taken at `y = x`, this
  is `Qfun x ≤ liminf`. The one extra input is that the eventual lower bounds are bounded above:
  `liminf` on `R` is `sSup` of that set, and the duality hypothesis alone does not bound
  `‖xn‖` elementarily; the uniform boundedness principle does. Apply `banach_steinhaus` to the
  pairing functionals `z ↦ ⟪emb (xn n), emb z⟫ = ⟪emb z, emb (xn n)⟫` (pointwise bounded by the
  hypothesis), get `‖g n‖ ≤ C'`, and read `‖xn n‖^2 = g n (xn n) ≤ ‖g n‖ ‖xn n‖`.
- **`existsUniqueMin_of_weakSeqCompact`.** `Jfun = Qfun - ell` dominates
  `A‖y‖² - ‖ell‖‖y‖ - B` with `A = (c/a0²)/(2(1+(b-a)²)) > 0` (coercivity + Poincare), so it is
  bounded below and has a minimising sequence with `J (xn n) < sInf + 1/(n+1)`; coercivity bounds
  that sequence explicitly (`R = max 1 ((‖ell‖ + B + 2)/A)`); `WeakSeqCompact` extracts a
  subsequence converging in the pairing, along which `J → sInf` by squeeze; the subgradient
  inequality at a fixed `y` (not through `liminf`) gives `J x ≤ J y` for every `y`; and
  `StrictConvexQ` gives uniqueness (two minimisers would make the midpoint strictly better than
  the infimum). For `a ≥ b`, `Omega` is empty, `grad y = 0` for every `y`
  (`lp_norm_eq_zero_of_measure_zero`), so `H` is a point and the statement is immediate.

## 5. What the Lean build certifies

Build from source, one Lean process at a time, into an empty folder outside the repository; the
record's own lake build folder is off `LEAN_PATH`; `LEAN_NUM_THREADS=2`; `nice -n 10`.

- toolchain Lean 4.34.0-rc2 (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`); Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`).
- 12 imported modules compiled from source (the record's `ELV1.Variation3`, `DRV1.Law`,
  `ELV1.FormB3`, `DRV1.Lattice`, `SOB1.Pointwise`, `S2b.FormB` plus the six wave-5
  `QW5S2B_*` modules), then the lane's 5 modules `QW5C_Mid`, `QW5C_Poincare`, `QW5C_WLSC`,
  `QW5C_Min`, `QW5C_Witness` — **17/17 exit 0, 0 errors, 0 sorry warnings**.
- axiom audit (environment walk over the lane namespace, `qw5_s2b_close_axioms.out`):
  **`QW5.S2bClose`: 41 theorems, non-standard 0**; the imported `QW5.S2bBuild`: 83 theorems,
  non-standard 0. Every one of the 124 printed axiom sets is exactly
  `[propext, Classical.choice, Quot.sound]`.
- source scan of the lane modules: **0** lines with `sorry / admit / axiom / native_decide /
  unsafe / implemented_by`.
- twins: **5/5 fail on content** (each exits 1 with an error inside the twin file); controls:
  **5/5 compile**.
- anchors: 12 imported sources, SHA-256 identical before and after the build.
- peak child resident memory: **3132.4 MiB** (dominated by loading Mathlib's oleans, as in the
  BUILD lane's 3129.5 MiB on the same recipe); the 17 per-module Lean wall times printed in the
  capture sum to 55 s.
- run ends `QW5_S2B_CLOSE BUILD OK`.

## 6. Numbers, each with its source

All numbers below are read out of the lane's captures by `qw5c_numbers.py`; none is typed by hand.

| number | value | source |
|---|---|---|
| imported modules compiled from source | 12 | `qw5_s2b_close_build.out` (§record modules) |
| lane modules compiled from source | 5 | `qw5_s2b_close_build.out` (§lane modules) |
| errors / sorry warnings over all 17 | 0 / 0 | `qw5_s2b_close_build.out` |
| theorems audited in `QW5.S2bClose` | 41 | `qw5_s2b_close_axioms.out`, `AUDIT` line |
| theorems audited in `QW5.S2bBuild` (imported) | 83 | `qw5_s2b_close_axioms.out`, `AUDIT` line |
| non-standard axiom sets | 0 of 124 | `qw5_s2b_close_axioms.out` (no `NON-STANDARD` line) |
| forbidden-token source lines | 0 | `qw5_s2b_close_build.out` |
| twins failing as required | 5/5 | `qw5_s2b_close_twins.out` |
| controls compiling as required | 5/5 | `qw5_s2b_close_twins.out` |
| anchors unchanged | 12/12 | `qw5_s2b_close_anchors.out` |
| peak child RSS | 3132.4 MiB | `qw5_s2b_close_build.out` |
| Lean wall time, summed over the 17 modules | 55 s | `qw5_s2b_close_build.out` (sum of the printed per-module seconds) |

These are build and audit statistics and printed signatures only: no measurement, no fit, no gate
number, no footing number. Nothing here enters the record without the rerunnable script and build
recipe in this folder.

## 7. Not claimed

- `ExistsUniqueMin` **unconditional**: not claimed; only the conditional theorem is proved, and
  `WeakSeqCompact` stays open (section 3).
- `WeakSeqCompact` itself: not proved, not assumed, not an axiom.
- Any statement about the ball/cube domain in `R^n`: not touched (the BUILD lane's F7 stays
  NOT BUILT); everything here is the 1-D interval `(a,b)`.
- Any gate word, any record file, any footing number: untouched.
- The BUILD lane's frozen *factored* coercivity form (its D1): not used anywhere in this lane;
  the record's `Qfun_coercive` (unfactored) is what carries the direct method.

## 8. Remaining open steps, named

1. `WeakSeqCompact a b` — sequential Banach–Alaoglu / Eberlein–Šmulian for `H a b`. The shortest
   route in the pinned Mathlib is a reflexivity/weak-topology layer for `L^2` plus the
   Eberlein–Šmulian theorem; failing that, the statement can be discharged in a future wave by
   proving `H` is isometric to a closed subspace of a separable Hilbert space and importing a
   weak-compactness theorem.
2. Row S2b's `EXISTENCE+UNIQUENESS` word for the record requires (1); this lane does not write it.
3. The multi-dimensional (ball/cube) extension of the whole floor list stays where
   `QW5_S2B_BUILD` left it: NOT BUILT.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
