import QWMD_Energy

/-!
# QW5_S2B_MULTID — the frozen floor list over `Omega`, as definitions

The four proved modules build the completion (`QWMD_Space`), the Hilbert-space instances
(`QWMD_Instances`) and the energy with its bounds and coercivity (`QWMD_Energy`). This module
states, as `def`s and never as axioms, the exact claims of the multi-dimensional floor. A
`def ... : Prop` is a statement without a proof; REPORT.md prints each one with its word.

The frozen statements are the S2B_BUILD/S2B_CLOSE list with `(a,b)` replaced by `Omega` and
`deriv` replaced by the vector gradient `grd`. `PoincareTest` carries the exact constant `C`
(`C = (b-a)^2` for the interval; the multi-D constants are fixed in `QWMD_Poincare`).
-/

noncomputable section

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E}

/-- **F4c** — midpoint gap of the record's exact density on the completion. -/
def MidpointGap (K : SOB1.Coef) (Ω : Set E) : Prop :=
  ∀ x y : H Ω,
    (K.c / K.a0 ^ 2) * phidens K (x - y) ≤
      (Qfun K x + Qfun K y) / 2 - Qfun K ((1 / 2 : ℝ) • (x + y))

/-- **F4d** — strict convexity of the energy on the completion. -/
def StrictConvexQ (K : SOB1.Coef) (Ω : Set E) : Prop :=
  ∀ x y : H Ω, x ≠ y → Qfun K ((1 / 2 : ℝ) • (x + y)) < (Qfun K x + Qfun K y) / 2

/-- **F4e** — weak lower semicontinuity, weak convergence stated by the duality pairing. -/
def WLSC (K : SOB1.Coef) (Ω : Set E) : Prop :=
  ∀ (x : H Ω) (xn : ℕ → H Ω),
    (∀ ell : H Ω →L[ℝ] ℝ, Tendsto (fun n => ell (xn n)) atTop (𝓝 (ell x))) →
      Qfun K x ≤ liminf (fun n => Qfun K (xn n)) atTop

/-- **F5 (test level)** — the Poincare inequality for test functions over `Omega`, with the
exact constant `C`. -/
def PoincareTest (C : ℝ) (Ω : Set E) : Prop :=
  ∀ u : SmoothCC Ω,
    (∫ x, u.1 x ^ 2 ∂(μΩ Ω)) ≤ C * ∫ x, ‖grd u.1 x‖ ^ 2 ∂(μΩ Ω)

/-- **F6** — existence and uniqueness of the minimiser of `Q - ell` on the completion. -/
def ExistsUniqueMin (K : SOB1.Coef) (Ω : Set E) (ell : H Ω →L[ℝ] ℝ) : Prop :=
  ∃! x : H Ω, ∀ y : H Ω, Qfun K x - ell x ≤ Qfun K y - ell y

/-- **W** — sequential Banach-Alaoglu (Eberlein-Smulian) for `H Omega`: every bounded sequence
has a subsequence converging in the duality pairing against every continuous linear functional. -/
def WeakSeqCompact (Ω : Set E) : Prop :=
  ∀ (xn : ℕ → H Ω), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
    ∃ (x : H Ω) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ ell : H Ω →L[ℝ] ℝ,
        Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x))

/-- **F3** — every element of the completion has a weak derivative: for every test `phi` and every
direction `v`, `integral (incl x) * (fderiv phi . v) + integral (grad x . v) * phi = 0`. -/
def HasWeakDeriv (Ω : Set E) : Prop :=
  ∀ (x : H Ω) (phi : SmoothCC Ω) (v : E),
    (∫ y, (incl Ω x : E → ℝ) y * (fderiv ℝ phi.1 y v) ∂(μΩ Ω)) +
      (∫ y, ⟪grad Ω x y, v⟫_ℝ * phi.1 y ∂(μΩ Ω)) = 0

/-- **The analytic input of the multi-D floor**: `grad` is injective on `H Omega`. Equivalent to
`PoincareTest C Omega` for any `C` (`poincareTest_iff_gradInj`, `QWMD_Poincare`). -/
def GradInj (Ω : Set E) : Prop := ∀ x : H Ω, grad Ω x = 0 → x = 0

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
