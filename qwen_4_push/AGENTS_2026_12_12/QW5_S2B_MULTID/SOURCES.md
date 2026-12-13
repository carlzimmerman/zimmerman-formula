# QW5_S2B_MULTID — SOURCES (every record file read, with commit pin)

Repo: `zimmerman-formula`, branch `main`, PUBLIC. Lane folder:
`qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/`. Everything outside that folder is read-only;
nothing here was edited, and no record file was rewritten.

## Wave briefs and dispatch

| file | commit pin | what it fixed here |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, commit discipline, lane words, Lean requirements (standard axioms, zero sorry, build from source outside the repo, peak RSS, witnesses, termination line) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `02abf2c08c` | the open item this lane was dispatched on: "S2b's ball/cube multi-D floor (the interval class is CLOSED outright)"; also the S2B_BUILD / S2B_CLOSE / WSEQ verdicts and their commit pins |

## Read-only Lean lanes (the machinery ported here)

| file | commit pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Space.lean` | `45bb388021` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Phi.lean` | `45bb388021` (imported unchanged by this lane: the scalar `phi` facts are dimension-free) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Energy.lean` | `45bb388021` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Poincare.lean` | `45bb388021` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/QW5S2B_Floor.lean` | `45bb388021` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_CLOSE/QW5C_Mid.lean` | `ea58fb92c4` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_CLOSE/QW5C_Poincare.lean` | `ea58fb92c4` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_CLOSE/QW5C_WLSC.lean` | `ea58fb92c4` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_CLOSE/QW5C_Min.lean` | `ea58fb92c4` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WSEQ/QW5W_Hilbert.lean` | `b76c15b767` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WSEQ/QW5W_Instances.lean` | `b76c15b767` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WSEQ/QW5W_Seq.lean` | `b76c15b767` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_WSEQ/QW5W_Min.lean` | `b76c15b767` |

## Record analytic input

`closure_2026_12_11/SPINE4_lean_foundations/S2b/` is **untracked in the record** (`git status`
shows `??`), so it is pinned by content, not by commit. The build's
`qwmd_anchors.out` prints its SHA-256 before and after the run; the pin is that hash.

| file | status | what it supplies |
|---|---|---|
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` | untracked; SHA-256 in `qwmd_anchors.out` | `SOB1.Coef` (fields `c`, `a0`, `c_pos`, `a0_pos`), `Coef.Pf`, `Coef.Df`, `Coef.Pf_subgrad`, and `Spine4.S2b.formB_bregman_lower` — the record's pointwise engine, applied here at `E = R` to the values of the vector gradient |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/WEAK_EXISTENCE.md` | untracked | the record's statement of the weak-existence problem that the S2b floor formalises |

## Pinned toolchain and library

| file | pin |
|---|---|
| `fable_independent_2026/lean_2026/lean-toolchain` | `f5265e3daa` — `leanprover/lean4:v4.34.0-rc2` |
| `fable_independent_2026/lean_2026/lake-manifest.json` | `358768f02a` — `mathlib` revision `85e3a25e006c35636f0e53b0e9296caca2685bc0` |

## Pinned Mathlib sources read (the only external facts this lane relies on)

Names and line numbers as of `mathlib 85e3a25e006c`; the build's axiom audit is the operative check.

| file | fact used |
|---|---|
| `Mathlib/MeasureTheory/Measure/SeparableMeasure.lean` | `MeasureTheory.IsSeparable` (instance for `[CountablyGenerated X] [SFinite μ]`, and for `μ.restrict s`), and `Lp.SecondCountableTopology` — the separability of `L^2(volume.restrict Omega)` for an **arbitrary** `Omega` (frozen question Q3) needed **no** new instance |
| `Mathlib/MeasureTheory/Measure/Haar/OfBasis.lean` | `MeasureSpace E` and `IsAddHaarMeasure volume` for a finite-dimensional real inner product space (so `volume.restrict Omega` is meaningful for every `Omega`) |
| `Mathlib/MeasureTheory/Function/LpSpace/Indicator.lean` | `Continuous.memLp_of_hasCompactSupport` |
| `Mathlib/Analysis/Calculus/FDeriv/Const.lean` | `HasCompactSupport.fderiv` |
| `Mathlib/Analysis/Calculus/Gradient/Basic.lean` | `gradient`, `gradient_eq_deriv'`, `InnerProductSpace.toDual` isometry (the lane defines `grd := toDual.symm . fderiv` so that it is `deriv` at `E = R`; `grd_eq_gradient` shows it is Mathlib's `gradient`) |
| `Mathlib/Analysis/Normed/Module/WeakDual.lean` | `WeakDual.isSeqCompact_closedBall` (sequential Banach-Alaoglu; its own TODO at :94 is stale), `WeakDual.eval_continuous` |
| `Mathlib/Analysis/InnerProductSpace/Dual.lean` | Frechet-Riesz `InnerProductSpace.toDual` |
| `Mathlib/Analysis/FunctionalSpaces/SobolevInequality.lean` | **used** (`QWMD_PoincareD`): `eLpNorm_le_eLpNorm_fderiv_of_le` with `p = q = 2 < finrank` for `d >= 3`, and with `p = 1`, `q = 2` for `d = 2`, on the bounded set `s = Omega`; constants `eLpNormLESNormFDerivOfLeConst`. This is the route that discharges the multi-D `PoincareTest` for every bounded measurable `Omega` |
| `Mathlib/MeasureTheory/Function/LpSeminorm/CompareExp.lean` | **used** (`QWMD_PoincareD`): `eLpNorm_le_eLpNorm_mul_rpow_measure_univ`, the `L^1 -> L^2` Holder step of the `d = 2` case, on the finite measure `volume.restrict Omega` |
| `Mathlib/MeasureTheory/Function/LpSeminorm/LpNorm.lean` | **used** (`QWMD_PoincareD`): `toReal_eLpNorm`, `ofReal_lpNorm` (the `eLpNorm`/real `lpNorm` bridge), and `Lp.norm_toLp` from `LpSpace/Basic.lean` |
| `Mathlib/Analysis/InnerProductSpace/PiL2.lean` | **used** (`QWMD_PoincareD`): `EuclideanSpace.equiv (Fin d) R` and `finrank_euclideanSpace_fin`, for the cube `[0,L]^d` as the image of a compact product of intervals |
| `Mathlib/MeasureTheory/Integral/DivergenceTheorem.lean` | **read, not used**: `integral_divergence_of_hasFDerivAt_off_countable_of_equiv` is the other route to the multi-D integration-by-parts behind F3 (`HasWeakDeriv`); it needs a `Preorder` on the domain, which `EuclideanSpace` does not carry, which is why F3 is left named here. Recorded so the next wave does not re-discover it. |

## What this lane did not read

No measurement data, no `astra_63_push/**`, no other lane's folder outside the four listed above.
`_scratch/` in this lane is untracked and not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
