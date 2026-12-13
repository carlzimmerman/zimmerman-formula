/-
QW9_S14B_FLUX — module 1: the derivative of the norm and of the unit-vector field off the origin,
and the derivative of a `0`-homogeneous extension (the tangential gradient over the radius).

These are the only calculus inputs the ball/S^2 Gauss flux lemma needs beyond the record's own
polar decomposition and whole-space integration by parts.  No record file is edited.
-/
import QW8Tr_TraceW
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Topology.Algebra.Module.ContinuousLinearMap.Basic

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW9.S14bFlux

open QW5.S14bT

variable {b : ℝ}

/-- The unit-vector field `x ↦ ‖x‖⁻¹ • x`. -/
def unitVec (x : X) : X := (‖x‖)⁻¹ • x

/-- The `0`-homogeneous extension of a function of the ambient space. -/
def homogExt (U : X → ℝ) : X → ℝ := fun x => U (unitVec x)

/-- The tangential component of the gradient of `U` at `θ`, in coordinates. -/
def tangGrad (U : X → ℝ) (θ : X) (j : Fin 3) : ℝ :=
  fderiv ℝ U θ (EuclideanSpace.single j 1) - θ j * fderiv ℝ U θ θ

theorem unitVec_smul {r : ℝ} (hr : 0 < r) {θ : X} (hθ : ‖θ‖ = 1) : unitVec (r • θ) = θ := by
  have hnorm : ‖r • θ‖ = r := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos hr, hθ, mul_one]
  simp only [unitVec, hnorm]
  rw [inv_smul_smul₀ hr.ne' θ]

theorem norm_smul_of_unit {r : ℝ} (hr : 0 < r) {θ : X} (hθ : ‖θ‖ = 1) : ‖r • θ‖ = r := by
  rw [norm_smul, Real.norm_eq_abs, abs_of_pos hr, hθ, mul_one]

/-! ## F1: the derivative of the norm off the origin -/

/-- **F1** — at `x ≠ 0` the norm of the ambient three-space has Fréchet derivative
`v ↦ ‖x‖⁻¹ ⟪x, v⟫`. -/
theorem hasFDerivAt_norm {x : X} (hx : x ≠ 0) :
    HasFDerivAt (fun y : X => ‖y‖) ((‖x‖)⁻¹ • innerSL ℝ x) x := by
  have hsq : HasFDerivAt (fun y : X => ‖y‖ ^ 2) (2 • innerSL ℝ x) x :=
    (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have hsqrt : HasDerivAt Real.sqrt (1 / (2 * Real.sqrt (‖x‖ ^ 2))) (‖x‖ ^ 2) :=
    Real.hasDerivAt_sqrt (by positivity)
  have hcomp : HasFDerivAt (fun y : X => Real.sqrt (‖y‖ ^ 2))
      ((1 / (2 * Real.sqrt (‖x‖ ^ 2))) • (2 • innerSL ℝ x)) x :=
    hsqrt.comp_hasFDerivAt x hsq
  have hfun : (fun y : X => Real.sqrt (‖y‖ ^ 2)) = fun y : X => ‖y‖ := by
    funext y
    exact Real.sqrt_sq (norm_nonneg y)
  rw [hfun] at hcomp
  have hCLM : (1 / (2 * Real.sqrt (‖x‖ ^ 2))) • (2 • innerSL ℝ x)
      = ((‖x‖)⁻¹) • innerSL ℝ x := by
    rw [Real.sqrt_sq (norm_nonneg x)]
    ext v
    simp only [smul_apply, innerSL_apply_apply, smul_eq_mul]
    ring
  rwa [hCLM] at hcomp


/-- The coordinate derivative of the norm. -/
theorem fderiv_norm_apply {x : X} (hx : x ≠ 0) (j : Fin 3) :
    fderiv ℝ (fun y : X => ‖y‖) x (EuclideanSpace.single j 1) = (unitVec x) j := by
  rw [(hasFDerivAt_norm hx).fderiv]
  simp only [smul_apply, innerSL_apply_apply, EuclideanSpace.inner_single_right, mul_one,
    smul_eq_mul, unitVec]
  simp [PiLp.smul_apply, WithLp.ofLp_smul]

/-! ## F2: the derivative of the unit-vector field -/

/-- The derivative of `y ↦ (‖y‖)⁻¹` at `x ≠ 0`. -/
theorem hasFDerivAt_invNorm {x : X} (hx : x ≠ 0) :
    HasFDerivAt (fun y : X => (‖y‖)⁻¹)
      ((ContinuousLinearMap.toSpanSingleton ℝ (-(‖x‖ ^ 2)⁻¹)).comp
        ((‖x‖)⁻¹ • innerSL ℝ x)) x :=
  (hasFDerivAt_inv (norm_ne_zero_iff.mpr hx)).comp x (hasFDerivAt_norm hx)

/-- **F2** — at `x ≠ 0`, the unit-vector field `y ↦ ‖y‖⁻¹ • y` has Fréchet derivative
`v ↦ ‖x‖⁻¹ v − ‖x‖⁻³ ⟪x, v⟫ x`.  The derivative is printed in the shape the product rule
delivers; `fderiv_unitVec_apply` is the coordinate form. -/
theorem hasFDerivAt_unitVec {x : X} (hx : x ≠ 0) :
    HasFDerivAt (fun y : X => (‖y‖)⁻¹ • y)
      ((‖x‖)⁻¹ • ContinuousLinearMap.id ℝ X
        + (ContinuousLinearMap.toSpanSingleton ℝ (-(‖x‖ ^ 2)⁻¹) ∘SL
            ((‖x‖)⁻¹ • innerSL ℝ x)).smulRight (id x)) x :=
  (hasFDerivAt_invNorm hx).smul (hasFDerivAt_id (x := x))

/-- The directional form of F2: `D(‖·‖⁻¹ • ·)(x) v = ‖x‖⁻¹ v − ‖x‖⁻³ ⟪x,v⟫ x`. -/
theorem fderiv_unitVec_apply {x v : X} (hx : x ≠ 0) :
    fderiv ℝ (fun y : X => (‖y‖)⁻¹ • y) x v
      = (‖x‖)⁻¹ • v + ((-(‖x‖ ^ 2)⁻¹ * ((‖x‖)⁻¹ * innerSL ℝ x v))) • x := by
  rw [(hasFDerivAt_unitVec hx).fderiv]
  simp only [add_apply, smul_apply, ContinuousLinearMap.smulRight_apply,
    ContinuousLinearMap.id_apply, ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.toSpanSingleton_apply, innerSL_apply_apply, smul_eq_mul, id_eq]
  congr 1
  congr 1
  ring

/-! ## F3: the derivative of a `0`-homogeneous extension -/

/-- **F3** (radial form) — at `x = r • θ` with `‖θ‖ = 1`, the `0`-homogeneous extension
`y ↦ U (‖y‖⁻¹ • y)` has coordinate derivative
`r⁻¹ (∂_j U(θ) − θ_j D_θ U(θ))`: the tangential gradient divided by the radius. -/
theorem fderiv_homog_smul {U : X → ℝ} {r : ℝ} (hr : 0 < r) {θ : X} (hθ : ‖θ‖ = 1)
    (hU : DifferentiableAt ℝ U θ) (j : Fin 3) :
    fderiv ℝ (homogExt U) (r • θ) (EuclideanSpace.single j 1)
      = r⁻¹ * (fderiv ℝ U θ (EuclideanSpace.single j 1) - θ j * fderiv ℝ U θ θ) := by
  have hx : r • θ ≠ 0 := by
    intro h
    have h1 : ‖r • θ‖ = 0 := by rw [h, norm_zero]
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos hr, hθ, mul_one] at h1
    exact hr.ne' h1
  have hunit : unitVec (r • θ) = θ := unitVec_smul hr hθ
  have hunit2 : (‖r • θ‖)⁻¹ • (r • θ) = θ := by
    rw [norm_smul_of_unit hr hθ]
    exact inv_smul_smul₀ hr.ne' θ
  have hnorm : ‖r • θ‖ = r := norm_smul_of_unit hr hθ
  have hcomp : fderiv ℝ (homogExt U) (r • θ)
      = (fderiv ℝ U θ).comp (fderiv ℝ (fun y : X => (‖y‖)⁻¹ • y) (r • θ)) := by
    have h := fderiv_comp (𝕜 := ℝ) (f := fun y : X => (‖y‖)⁻¹ • y) (g := U) (x := r • θ)
      (by show DifferentiableAt ℝ U (unitVec (r • θ)); rw [hunit]; exact hU)
      (by exact (hasFDerivAt_unitVec hx).differentiableAt)
    rw [show (U ∘ fun y : X => (‖y‖)⁻¹ • y) = homogExt U from rfl] at h
    rw [hunit2] at h
    exact h
  have hin1 : (innerSL ℝ (r • θ)) (EuclideanSpace.single j 1) = r * θ j := by
    rw [innerSL_apply_apply, inner_smul_left, EuclideanSpace.inner_single_right]
    simp
  rw [hcomp, ContinuousLinearMap.comp_apply, fderiv_unitVec_apply hx, hnorm, hin1]
  simp only [map_add, map_sub, map_smul, ContinuousLinearMap.map_smul, smul_eq_mul,
    EuclideanSpace.inner_single_right, innerSL_apply_apply]
  have hrne : r ≠ 0 := hr.ne'
  field_simp
  ring

/-- **F3** — for `U` differentiable at `θ = ‖x‖⁻¹ • x`, the `0`-homogeneous extension
`y ↦ U (‖y‖⁻¹ • y)` has coordinate derivative
`‖x‖⁻¹ (∂_j U(θ) − θ_j D_θ U(θ))`. -/
theorem fderiv_homog_apply {U : X → ℝ} {x : X} (hx : x ≠ 0) (j : Fin 3)
    (hU : DifferentiableAt ℝ U (unitVec x)) :
    fderiv ℝ (homogExt U) x (EuclideanSpace.single j 1)
      = (‖x‖)⁻¹ * (fderiv ℝ U (unitVec x) (EuclideanSpace.single j 1)
          - (unitVec x) j * fderiv ℝ U (unitVec x) (unitVec x)) := by
  have hxne : ‖x‖ ≠ 0 := norm_ne_zero_iff.mpr hx
  have hx' : x = ‖x‖ • unitVec x := (smul_inv_smul₀ hxne x).symm
  have hθ : ‖unitVec x‖ = 1 := by
    rw [unitVec, norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos (norm_pos_iff.mpr hx)]
    exact inv_mul_cancel₀ hxne
  conv_lhs => rw [hx']
  exact fderiv_homog_smul (norm_pos_iff.mpr hx) hθ hU j

end QW9.S14bFlux
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
