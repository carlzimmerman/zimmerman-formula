import QW5S2B_Floor
import S2b.FormB

/-!
# QW5_S2B_CLOSE — the midpoint gap on the completion (F4c closed)

`Spine4.S2b.formB_midpoint_gap` is the record's pointwise engine: the Bregman midpoint deficit of
the exact profile controls the mixed cubic density of the gradient difference. `MidpointGap` is
that inequality integrated over `Omega`, with the coefficient equalities carried a.e. by
`Lp.coeFn_sub` and `Lp.coeFn_smul` (the linearity of `grad` on `H` is exact, because `grad` is a
continuous linear map; only its pointwise realization is a.e.).
-/

noncomputable section

open MeasureTheory
open QW5.S2bBuild

namespace QW5.S2bClose

variable {a b : ℝ}

/-! ## A.e. coefficient equalities -/

theorem grad_sub_coeFn (x y : H a b) :
    (grad a b (x - y) : ℝ → ℝ) =ᵐ[μΩ a b] fun t => grad a b x t - grad a b y t := by
  have h : grad a b (x - y) = grad a b x - grad a b y := by rw [map_sub]
  rw [h]
  filter_upwards [Lp.coeFn_sub (grad a b x) (grad a b y)] with t h1
  rw [h1]
  simp only [Pi.sub_apply]

theorem grad_mid_coeFn (x y : H a b) :
    (grad a b ((1 / 2 : ℝ) • (x + y)) : ℝ → ℝ) =ᵐ[μΩ a b]
      fun t => (grad a b x t + grad a b y t) / 2 := by
  have h : grad a b ((1 / 2 : ℝ) • (x + y)) = (1 / 2 : ℝ) • (grad a b x + grad a b y) := by
    rw [map_smul, map_add]
  rw [h]
  filter_upwards [Lp.coeFn_smul (1 / 2 : ℝ) (grad a b x + grad a b y),
    Lp.coeFn_add (grad a b x) (grad a b y)] with t h1 h2
  simp only [Pi.smul_apply, Pi.add_apply] at h1 h2 ⊢
  rw [h1, h2]
  ring

/-! ## Integrability of the exact density along an element of the completion -/

theorem measurable_phi (K : SOB1.Coef) : Measurable fun s : ℝ => phi K.a0 s := by
  unfold phi
  exact (measurable_id.pow_const 3).div (measurable_const.add measurable_id)

theorem aestronglyMeasurable_phi_grad (K : SOB1.Coef) (x : H a b) :
    AEStronglyMeasurable (fun t => phi K.a0 (|grad a b x t| / 4)) (μΩ a b) := by
  have h1 : AEMeasurable (fun t => |grad a b x t| / 4) (μΩ a b) :=
    ((Lp.aestronglyMeasurable (grad a b x)).aemeasurable.norm).div_const 4
  exact (Measurable.comp_aemeasurable (measurable_phi K) h1).aestronglyMeasurable

theorem integrable_phi_grad (K : SOB1.Coef) (x : H a b) :
    Integrable (fun t => phi K.a0 (|grad a b x t| / 4)) (μΩ a b) := by
  have hmeas := aestronglyMeasurable_phi_grad (K := K) x
  refine Integrable.mono' (g := fun t => ‖grad a b x t‖ ^ 2)
    ((Lp.memLp (grad a b x)).integrable_norm_pow two_ne_zero) hmeas ?_
  filter_upwards with t
  rw [Real.norm_eq_abs, abs_of_nonneg (phi_nonneg K.a0_pos (by positivity))]
  have h1 : phi K.a0 (|grad a b x t| / 4) ≤ (|grad a b x t| / 4) ^ 2 :=
    phi_le_sq K.a0_pos (by positivity)
  have h2 : (|grad a b x t| / 4) ^ 2 ≤ ‖grad a b x t‖ ^ 2 := by
    rw [Real.norm_eq_abs]
    nlinarith [abs_nonneg (grad a b x t), sq_abs (grad a b x t)]
  linarith

/-! ## The pointwise engine, at `E = R` and in the shape the completion needs -/

/-- The record's pointwise midpoint gap at `E = R`, with the two Bregman directions
`(X - Y)/2` and `-(X - Y)/2` averaged. Nothing about `H` enters here. -/
theorem formB_midpoint_gap_real (K : SOB1.Coef) (X Y : ℝ) :
    (K.c / K.a0 ^ 2) * phi K.a0 (|X - Y| / 4) ≤
      (K.Pf X + K.Pf Y) / 2 - K.Pf ((X + Y) / 2) := by
  have h1 := Spine4.S2b.formB_bregman_lower (E := ℝ) K ((X + Y) / 2) ((X - Y) / 2)
  have h2 := Spine4.S2b.formB_bregman_lower (E := ℝ) K ((X + Y) / 2) (-((X - Y) / 2))
  simp only [Real.norm_eq_abs, Real.inner_apply, phi] at h1 h2 ⊢
  rw [abs_neg] at h2
  rw [show |(X - Y) / 2| / 2 = |X - Y| / 4 by rw [abs_div, abs_two]; ring] at h1 h2
  rw [show (X + Y) / 2 + (X - Y) / 2 = X by ring] at h1
  rw [show (X + Y) / 2 + -((X - Y) / 2) = Y by ring] at h2
  linarith

/-- **F4c, closed**: `MidpointGap` verbatim, integrated over `Omega`. -/
theorem midpointGap (K : SOB1.Coef) (a b : ℝ) : MidpointGap K a b := by
  intro x y
  have hX : Integrable (fun t => K.Pf (grad a b x t)) (μΩ a b) := integrable_Pf_grad K x
  have hY : Integrable (fun t => K.Pf (grad a b y t)) (μΩ a b) := integrable_Pf_grad K y
  have hM : Integrable (fun t => K.Pf (grad a b ((1 / 2 : ℝ) • (x + y)) t)) (μΩ a b) :=
    integrable_Pf_grad K _
  have hXY : Integrable (fun t => (K.Pf (grad a b x t) + K.Pf (grad a b y t)) / 2)
      (μΩ a b) := by
    simpa only [Pi.add_apply] using (hX.add hY).div_const 2
  have hL : Integrable (fun t => (K.c / K.a0 ^ 2) * phi K.a0 (|grad a b (x - y) t| / 4))
      (μΩ a b) := (integrable_phi_grad K (x - y)).const_mul _
  have hR : Integrable (fun t => (K.Pf (grad a b x t) + K.Pf (grad a b y t)) / 2 -
      K.Pf (grad a b ((1 / 2 : ℝ) • (x + y)) t)) (μΩ a b) := hXY.sub hM
  have hbound : ∀ᵐ t ∂(μΩ a b),
      (K.c / K.a0 ^ 2) * phi K.a0 (|grad a b (x - y) t| / 4) ≤
        (K.Pf (grad a b x t) + K.Pf (grad a b y t)) / 2 -
          K.Pf (grad a b ((1 / 2 : ℝ) • (x + y)) t) := by
    filter_upwards [grad_sub_coeFn x y, grad_mid_coeFn x y] with t hx hm
    rw [hx, hm]
    exact formB_midpoint_gap_real K (grad a b x t) (grad a b y t)
  have e1 : ∫ t, ((K.Pf (grad a b x t) + K.Pf (grad a b y t)) / 2 -
      K.Pf (grad a b ((1 / 2 : ℝ) • (x + y)) t)) ∂(μΩ a b)
      = (∫ t, (K.Pf (grad a b x t) + K.Pf (grad a b y t)) / 2 ∂(μΩ a b)) -
        (∫ t, K.Pf (grad a b ((1 / 2 : ℝ) • (x + y)) t) ∂(μΩ a b)) :=
    integral_sub hXY hM
  have e2 : (∫ t, (K.Pf (grad a b x t) + K.Pf (grad a b y t)) / 2 ∂(μΩ a b))
      = (∫ t, (K.Pf (grad a b x t) + K.Pf (grad a b y t)) ∂(μΩ a b)) / 2 :=
    integral_div 2 _
  have e3 : (∫ t, (K.Pf (grad a b x t) + K.Pf (grad a b y t)) ∂(μΩ a b))
      = (∫ t, K.Pf (grad a b x t) ∂(μΩ a b)) + (∫ t, K.Pf (grad a b y t) ∂(μΩ a b)) :=
    integral_add hX hY
  have e4 : (Qfun K x + Qfun K y) / 2 - Qfun K ((1 / 2 : ℝ) • (x + y))
      = ((∫ t, K.Pf (grad a b x t) ∂(μΩ a b)) + (∫ t, K.Pf (grad a b y t) ∂(μΩ a b))) / 2 -
        (∫ t, K.Pf (grad a b ((1 / 2 : ℝ) • (x + y)) t) ∂(μΩ a b)) := rfl
  calc (K.c / K.a0 ^ 2) * phidens K (x - y)
      = ∫ t, (K.c / K.a0 ^ 2) * phi K.a0 (|grad a b (x - y) t| / 4) ∂(μΩ a b) := by
        rw [phidens, integral_const_mul]
    _ ≤ ∫ t, ((K.Pf (grad a b x t) + K.Pf (grad a b y t)) / 2 -
          K.Pf (grad a b ((1 / 2 : ℝ) • (x + y)) t)) ∂(μΩ a b) :=
        integral_mono_ae hL hR hbound
    _ = (Qfun K x + Qfun K y) / 2 - Qfun K ((1 / 2 : ℝ) • (x + y)) := by
        linarith [e1, e2, e3, e4]

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
