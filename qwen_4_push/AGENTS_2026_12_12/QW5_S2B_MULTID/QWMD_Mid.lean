import QWMD_Floor

/-!
# QW5_S2B_MULTID — the midpoint gap on the completion over `Omega` (F4c)

`Spine4.S2b.formB_midpoint_gap` is the record's pointwise engine: the Bregman midpoint deficit of
the exact profile controls the mixed cubic density of the gradient difference. `MidpointGap` is
that inequality integrated over `Omega`, with the coefficient equalities carried a.e. by
`Lp.coeFn_sub` and `Lp.coeFn_smul` (the linearity of `grad` on `H` is exact, because `grad` is a
continuous linear map; only its pointwise realization is a.e.).

Nothing in this module uses dimension 1: the record's engine `formB_bregman_lower` is already
polymorphic in the value space, and the only analytic input is integrability of
`phi(||grad||/4)`, already proved in `QWMD_Energy`.
-/

noncomputable section

open MeasureTheory
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

open QW5.S2bBuild (phi phi_nonneg phi_le_sq)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E}

/-! ## A.e. coefficient equalities -/

theorem grad_sub_coeFn (x y : H Ω) :
    (grad Ω (x - y) : E → E) =ᵐ[μΩ Ω] fun t => grad Ω x t - grad Ω y t := by
  have h : grad Ω (x - y) = grad Ω x - grad Ω y := by rw [map_sub]
  rw [h]
  filter_upwards [Lp.coeFn_sub (grad Ω x) (grad Ω y)] with t h1
  rw [h1]
  simp only [Pi.sub_apply]

theorem grad_mid_coeFn (x y : H Ω) :
    (grad Ω ((1 / 2 : ℝ) • (x + y)) : E → E) =ᵐ[μΩ Ω]
      fun t => (1 / 2 : ℝ) • (grad Ω x t + grad Ω y t) := by
  have h : grad Ω ((1 / 2 : ℝ) • (x + y)) = (1 / 2 : ℝ) • (grad Ω x + grad Ω y) := by
    rw [map_smul, map_add]
  rw [h]
  filter_upwards [Lp.coeFn_smul (1 / 2 : ℝ) (grad Ω x + grad Ω y),
    Lp.coeFn_add (grad Ω x) (grad Ω y)] with t h1 h2
  simp only [Pi.smul_apply, Pi.add_apply] at h1 h2 ⊢
  rw [h1, h2]

/-! ## The pointwise engine, at `E = R` and in the shape the completion needs -/

/-- The record's pointwise midpoint gap at a general `E`, with the two Bregman directions
`2^{-1} • (X - Y)` and its negative averaged. `formB_bregman_lower` is the record's engine and is
already polymorphic in `E`; `K.Pf` is radial, so the norm of the vector enters `phi` exactly. -/
theorem formB_midpoint_gap_vec (K : SOB1.Coef) (X Y : E) :
    (K.c / K.a0 ^ 2) * phi K.a0 (‖X - Y‖ / 4) ≤
      (K.Pf X + K.Pf Y) / 2 - K.Pf ((1 / 2 : ℝ) • (X + Y)) := by
  set p : E := (1 / 2 : ℝ) • (X + Y) with hp
  set q : E := (1 / 2 : ℝ) • (X - Y) with hq
  have h1 := Spine4.S2b.formB_bregman_lower (E := E) K p q
  have h2 := Spine4.S2b.formB_bregman_lower (E := E) K p (-q)
  have hp1 : p + q = X := by rw [hp, hq]; module
  have hp2 : p + -q = Y := by rw [hp, hq]; module
  have hq1 : ‖q‖ = ‖X - Y‖ / 2 := by
    rw [hq, norm_smul, Real.norm_eq_abs, abs_of_pos (by norm_num : (0:ℝ) < 1 / 2)]
    ring
  have hq0 : ‖-q‖ = ‖q‖ := norm_neg q
  have hi : inner ℝ (K.Df p) (-q) = -inner ℝ (K.Df p) q := inner_neg_right ..
  rw [hp1, hq1] at h1
  rw [hp2, hq0, hq1, hi] at h2
  have hq4 : ‖X - Y‖ / 2 / 2 = ‖X - Y‖ / 4 := by ring
  rw [hq4] at h1 h2
  simp only [phi] at h1 h2 ⊢
  linarith

/-- **F4c, closed**: `MidpointGap` verbatim, integrated over `Omega`. -/
theorem midpointGap (K : SOB1.Coef) (Ω : Set E) : MidpointGap K Ω := by
  intro x y
  have hX : Integrable (fun t => K.Pf (grad Ω x t)) (μΩ Ω) := integrable_Pf_grad K x
  have hY : Integrable (fun t => K.Pf (grad Ω y t)) (μΩ Ω) := integrable_Pf_grad K y
  have hM : Integrable (fun t => K.Pf (grad Ω ((1 / 2 : ℝ) • (x + y)) t)) (μΩ Ω) :=
    integrable_Pf_grad K _
  have hXY : Integrable (fun t => (K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) / 2)
      (μΩ Ω) := by
    simpa only [Pi.add_apply] using (hX.add hY).div_const 2
  have hL : Integrable (fun t => (K.c / K.a0 ^ 2) * phi K.a0 (‖grad Ω (x - y) t‖ / 4))
      (μΩ Ω) := (integrable_phi_grad K (x - y)).const_mul _
  have hR : Integrable (fun t => (K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) / 2 -
      K.Pf (grad Ω ((1 / 2 : ℝ) • (x + y)) t)) (μΩ Ω) := hXY.sub hM
  have hbound : ∀ᵐ t ∂(μΩ Ω),
      (K.c / K.a0 ^ 2) * phi K.a0 (‖grad Ω (x - y) t‖ / 4) ≤
        (K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) / 2 -
          K.Pf (grad Ω ((1 / 2 : ℝ) • (x + y)) t) := by
    filter_upwards [grad_sub_coeFn x y, grad_mid_coeFn x y] with t hx hm
    rw [hx, hm]
    exact formB_midpoint_gap_vec K (grad Ω x t) (grad Ω y t)
  have e1 : ∫ t, ((K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) / 2 -
      K.Pf (grad Ω ((1 / 2 : ℝ) • (x + y)) t)) ∂(μΩ Ω)
      = (∫ t, (K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) / 2 ∂(μΩ Ω)) -
        (∫ t, K.Pf (grad Ω ((1 / 2 : ℝ) • (x + y)) t) ∂(μΩ Ω)) :=
    integral_sub hXY hM
  have e2 : (∫ t, (K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) / 2 ∂(μΩ Ω))
      = (∫ t, (K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) ∂(μΩ Ω)) / 2 :=
    integral_div 2 _
  have e3 : (∫ t, (K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) ∂(μΩ Ω))
      = (∫ t, K.Pf (grad Ω x t) ∂(μΩ Ω)) + (∫ t, K.Pf (grad Ω y t) ∂(μΩ Ω)) :=
    integral_add hX hY
  have e4 : (Qfun K x + Qfun K y) / 2 - Qfun K ((1 / 2 : ℝ) • (x + y))
      = ((∫ t, K.Pf (grad Ω x t) ∂(μΩ Ω)) + (∫ t, K.Pf (grad Ω y t) ∂(μΩ Ω))) / 2 -
        (∫ t, K.Pf (grad Ω ((1 / 2 : ℝ) • (x + y)) t) ∂(μΩ Ω)) := rfl
  calc (K.c / K.a0 ^ 2) * phidens K (x - y)
      = ∫ t, (K.c / K.a0 ^ 2) * phi K.a0 (‖grad Ω (x - y) t‖ / 4) ∂(μΩ Ω) := by
        rw [phidens, integral_const_mul]
    _ ≤ ∫ t, ((K.Pf (grad Ω x t) + K.Pf (grad Ω y t)) / 2 -
          K.Pf (grad Ω ((1 / 2 : ℝ) • (x + y)) t)) ∂(μΩ Ω) :=
        integral_mono_ae hL hR hbound
    _ = (Qfun K x + Qfun K y) / 2 - Qfun K ((1 / 2 : ℝ) • (x + y)) := by
        linarith [e1, e2, e3, e4]

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/