import QWMD_Space
import QW5S2B_Phi
import S2b.FormB

/-!
# QW5_S2B_MULTID — the record's energy on the completion over `Omega`

`Qfun K x = integral_Omega K.Pf (grad x)` with the record's exact profile `K.Pf` of
`closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean`, and the density
`phidens K x = integral_Omega phi K.a0 (||grad x|| / 4)` with the exact
`phi a s = s^3/(a+s)` of `QW5S2B_Phi` (imported unchanged from the S2B_BUILD lane; the scalar
facts are dimension-free). The 1-D lane wrote `|grad x|`; here the gradient is a vector and the
scalar entering `phi` is its norm, which is monotone and non-negative exactly as before.

* `Qfun_le`, `Qfun_nonneg`, `Qfun_eq_zero`: well-definedness and the quadratic upper bound;
* `Qfun_coercive`: `Q >= (c/a0^2)(||grad||^2/2 - 2 vol(Omega))`, the exact offset carried;
  `vol(Omega)` is `(muOmega Omega).real univ` (a hypothesis `IsFiniteMeasure (muOmega Omega)`,
  inhabited for the ball and the cube by `isFiniteMeasure_ball`/`isFiniteMeasure_box`).
-/

noncomputable section

open MeasureTheory
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

open QW5.S2bBuild (phi phi_nonneg phi_le_sq phi_eq_zero_iff phi_mono)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E}

/-- The lane energy: `integral_Omega P(grad x)`. -/
def Qfun (K : SOB1.Coef) (x : H Ω) : ℝ := ∫ y, K.Pf (grad Ω x y) ∂(μΩ Ω)

/-- The exact `phi`-density of the gradient of an element of the completion. -/
def phidens (K : SOB1.Coef) (x : H Ω) : ℝ :=
  ∫ y, phi K.a0 (‖grad Ω x y‖ / 4) ∂(μΩ Ω)

theorem Pf_zero (K : SOB1.Coef) : K.Pf (0 : E) = 0 := by
  unfold SOB1.Coef.Pf
  simp [DRV1.LAT.fB_zero]

theorem Df_zero (K : SOB1.Coef) : K.Df (0 : E) = 0 := by
  unfold SOB1.Coef.Df
  simp

/-- Integrability of the energy density along any element of the completion. -/
theorem integrable_Pf_grad (K : SOB1.Coef) (x : H Ω) :
    Integrable (fun y => K.Pf (grad Ω x y)) (μΩ Ω) := by
  have hmeas : AEStronglyMeasurable (fun y => K.Pf (grad Ω x y)) (μΩ Ω) :=
    K.Pf_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable _)
  refine Integrable.mono' (g := fun y => (K.c / K.a0 ^ 2) * ‖grad Ω x y‖ ^ 2)
    ((Lp.memLp (grad Ω x)).integrable_norm_pow two_ne_zero |>.const_mul (K.c / K.a0 ^ 2))
    hmeas (Filter.Eventually.of_forall fun y => ?_)
  rw [Real.norm_eq_abs, abs_of_nonneg (K.Pf_nonneg _)]
  exact K.Pf_le _

theorem Qfun_nonneg (K : SOB1.Coef) (x : H Ω) : 0 ≤ Qfun K x :=
  integral_nonneg fun y => K.Pf_nonneg _

theorem Qfun_eq_zero (K : SOB1.Coef) : Qfun (Ω := Ω) K 0 = 0 := by
  have hzero : grad Ω (0 : H Ω) = 0 := map_zero _
  have : ∫ y, K.Pf ((0 : Lp E 2 (μΩ Ω)) y) ∂(μΩ Ω) = ∫ y, (0 : ℝ) ∂(μΩ Ω) := by
    apply integral_congr_ae
    filter_upwards [Lp.coeFn_zero (E := E) (p := 2) (μ := μΩ Ω)] with y hy
    rw [hy]
    simpa using Pf_zero K
  unfold Qfun
  rw [hzero, this, integral_zero]

/-- Quadratic upper bound: the exact density is dominated by `(c/a0^2)||grad||^2`. -/
theorem Qfun_le (K : SOB1.Coef) (x : H Ω) :
    Qfun K x ≤ (K.c / K.a0 ^ 2) * ‖grad Ω x‖ ^ 2 := by
  have hbound : ∀ y, K.Pf (grad Ω x y) ≤ (K.c / K.a0 ^ 2) * ‖grad Ω x y‖ ^ 2 :=
    fun y => K.Pf_le _
  have hint : Integrable (fun y => (K.c / K.a0 ^ 2) * ‖grad Ω x y‖ ^ 2) (μΩ Ω) :=
    ((Lp.memLp (grad Ω x)).integrable_norm_pow two_ne_zero).const_mul _
  calc Qfun K x ≤ ∫ y, (K.c / K.a0 ^ 2) * ‖grad Ω x y‖ ^ 2 ∂(μΩ Ω) :=
        integral_mono (integrable_Pf_grad K x) hint hbound
    _ = (K.c / K.a0 ^ 2) * ∫ y, ‖grad Ω x y‖ ^ 2 ∂(μΩ Ω) := integral_const_mul _ _
    _ = (K.c / K.a0 ^ 2) * ‖grad Ω x‖ ^ 2 := by
        rw [lp_norm_sq]

/-- **Coercivity with the exact offset**: `Q >= (c/a0^2)(||grad||^2/2 - 2 vol(Omega))`. -/
theorem Qfun_coercive (K : SOB1.Coef) (hΩ : IsFiniteMeasure (μΩ Ω)) (x : H Ω) :
    (K.c / K.a0 ^ 2) * ‖grad Ω x‖ ^ 2 / 2 - 2 * K.c * (μΩ Ω).real Set.univ ≤ Qfun K x := by
  have hbound : ∀ y, K.c / K.a0 ^ 2 * ‖grad Ω x y‖ ^ 2 / 2 - 2 * K.c ≤
      K.Pf (grad Ω x y) := fun y => K.Pf_ge _
  have hbase : Integrable (fun y => K.c / K.a0 ^ 2 * ‖grad Ω x y‖ ^ 2 / 2) (μΩ Ω) :=
    (((Lp.memLp (grad Ω x)).integrable_norm_pow two_ne_zero).const_mul _).div_const 2
  have hint : Integrable (fun y => K.c / K.a0 ^ 2 * ‖grad Ω x y‖ ^ 2 / 2 - 2 * K.c)
      (μΩ Ω) := hbase.sub (integrable_const _)
  have hmono : (∫ y, (K.c / K.a0 ^ 2 * ‖grad Ω x y‖ ^ 2 / 2 - 2 * K.c) ∂(μΩ Ω)) ≤
      Qfun K x := integral_mono hint (integrable_Pf_grad K x) hbound
  have hnorm : (∫ y, ‖grad Ω x y‖ ^ 2 ∂(μΩ Ω)) = ‖grad Ω x‖ ^ 2 :=
    (lp_norm_sq (grad Ω x)).symm
  have hfun : (fun y => K.c / K.a0 ^ 2 * ‖grad Ω x y‖ ^ 2 / 2) =
      fun y => (K.c / K.a0 ^ 2 / 2) * ‖grad Ω x y‖ ^ 2 := by
    funext y
    ring
  have h1 : (∫ y, (K.c / K.a0 ^ 2 * ‖grad Ω x y‖ ^ 2 / 2) ∂(μΩ Ω)) =
      (K.c / K.a0 ^ 2) * ‖grad Ω x‖ ^ 2 / 2 := by
    rw [hfun, integral_const_mul, hnorm]
    ring
  have h2 : (∫ y, (2 * K.c : ℝ) ∂(μΩ Ω)) = 2 * K.c * (μΩ Ω).real Set.univ := by
    rw [integral_const, smul_eq_mul]
    ring
  have hsplit : (∫ y, (K.c / K.a0 ^ 2 * ‖grad Ω x y‖ ^ 2 / 2 - 2 * K.c) ∂(μΩ Ω)) =
      (K.c / K.a0 ^ 2) * ‖grad Ω x‖ ^ 2 / 2 - 2 * K.c * (μΩ Ω).real Set.univ := by
    rw [integral_sub hbase (integrable_const _), h1, h2]
  rw [hsplit] at hmono
  exact hmono

/-- Integrability of the exact `phi`-density along any element of the completion. -/
theorem integrable_phi_grad (K : SOB1.Coef) (x : H Ω) :
    Integrable (fun y => phi K.a0 (‖grad Ω x y‖ / 4)) (μΩ Ω) := by
  have hmeas : AEStronglyMeasurable (fun y => phi K.a0 (‖grad Ω x y‖ / 4)) (μΩ Ω) := by
    have h1 : AEMeasurable (fun y => ‖grad Ω x y‖ / 4) (μΩ Ω) :=
      (Lp.aestronglyMeasurable (grad Ω x)).aemeasurable.norm.div_const 4
    have h2 : Measurable fun s : ℝ => phi K.a0 s := by
      unfold phi
      exact (measurable_id.pow_const 3).div (measurable_const.add measurable_id)
    exact (h2.comp_aemeasurable h1).aestronglyMeasurable
  refine Integrable.mono' (g := fun y => ‖grad Ω x y‖ ^ 2)
    ((Lp.memLp (grad Ω x)).integrable_norm_pow two_ne_zero) hmeas ?_
  filter_upwards with y
  rw [Real.norm_eq_abs, abs_of_nonneg (phi_nonneg K.a0_pos (by positivity))]
  have h1 : phi K.a0 (‖grad Ω x y‖ / 4) ≤ (‖grad Ω x y‖ / 4) ^ 2 :=
    phi_le_sq K.a0_pos (by positivity)
  have h2 : (‖grad Ω x y‖ / 4) ^ 2 ≤ ‖grad Ω x y‖ ^ 2 := by
    nlinarith [norm_nonneg (grad Ω x y)]
  linarith

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
