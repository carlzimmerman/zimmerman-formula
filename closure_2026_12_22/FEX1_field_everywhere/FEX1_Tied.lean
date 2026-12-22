import FEX1_Main
noncomputable section
open MeasureTheory Metric Filter
open scoped ContDiff
open Astra63.Gap (Space gradients Minimizer Adherent Source)
open FEX1
/-! FEX1: the main statement with nothing left loose. Written by the independent reviewer, who noticed that the frozen `FieldEverywhere` does not say that
the round lump f0 is smooth, round and >= 0, nor what the vector field H in the energy is. Here H is continuous, of compact support, with div H = f - f0. -/
theorem FEX1.tied_of_parts (hA : VectorSource) (hR : ∀ K, RoundReference K) (hB : ∀ K, HasPotential K) (K : SOB1.Coef) :
  ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  ∃ (u : Space → ℝ) (g : Space → Space) (f0 : Space → ℝ) (p H : Space → Space),
    (ContDiff ℝ ∞ f0 ∧ HasCompactSupport f0 ∧ (∀ x, 0 ≤ f0 x) ∧ (∀ x y, ‖x‖ = ‖y‖ → f0 x = f0 y) ∧ (∃ u0, Potential u0 p) ∧
      Continuous H ∧ HasCompactSupport H ∧ ∀ φ, Test φ → (∫ x, inner ℝ (H x) (gradient φ x)) = - ∫ x, (f x - f0 x) * φ x) ∧
    Potential u g ∧ Solves K f g ∧
    (∫ x, f0 x) = (∫ x, f x) ∧ Round K f0 p ∧ Solves K f0 p ∧
    Minimizer K volume gradients p H (fun x => g x - p x) ∧
    (∀ r, Minimizer K volume gradients p H r → (fun x => g x - p x) =ᵐ[volume] r) ∧
    Integrable (fun x => ‖g x - p x‖ ^ 3 / (K.a0 + ‖g x - p x‖)) volume := by
  intro f hf hfc hf0
  obtain ⟨f0, u0, p, s0, c0, n0, r0, hM, hRd, hP, hS⟩ := hR K (∫ x, f x) (integral_nonneg hf0)
  have i0 : Integrable f0 volume := s0.continuous.integrable_of_hasCompactSupport c0
  have i1 : Integrable f volume := hf.integrable_of_hasCompactSupport hfc
  obtain ⟨H, Hc, Hs, Hw⟩ := hA (fun x => f x - f0 x) (hf.sub s0.continuous) (hfc.sub c0) (by rw [integral_sub i1 i0, hM, sub_self])
  obtain ⟨q, qm, qu, qs, qw⟩ := Astra63.Gap.whole_space K hRd.cont (Astra63.Gap.compact_source Hc Hs)
  have qb : ∀ R : ℝ, IntegrableOn (fun x => ‖q x‖ ^ 2) (ball 0 R) volume := fun R => qs _ measure_ball_lt_top
  obtain ⟨v, hv⟩ := hB K q qm.1.meas qm.1.approx qb
  have e : (fun x => p x + q x - p x) = q := by funext x; abel
  refine ⟨fun x => u0 x + v x, fun x => p x + q x, f0, p, H, ⟨s0, c0, n0, r0, ⟨u0, hP⟩, Hc, Hs, Hw⟩, FEX1.C.Potential.add hP hv, ?_, hM, hRd, hS, ?_, ?_, ?_⟩
  · intro φ hφ
    obtain ⟨a1, a2⟩ := qw φ hφ.1 hφ.2
    obtain ⟨b1, b2⟩ := hS φ hφ
    obtain ⟨gc, gs⟩ := FEX1.C.grad_cont hφ
    have c1 : Integrable (fun x => inner ℝ (H x) (gradient φ x)) volume := by
      apply (Hc.inner gc).integrable_of_hasCompactSupport
      apply gs.mono
      intro x hx h0
      exact hx (by simp only [h0, inner_zero_right])
    have d := Hw φ hφ
    have eq1 : (fun x => inner ℝ (K.Df (p x + q x)) (gradient φ x)) = fun x => (inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x) +
        inner ℝ (K.Df (p x)) (gradient φ x)) + inner ℝ (H x) (gradient φ x) := by
      funext x; simp only [inner_sub_left]; ring
    have k1 : Integrable (fun x => f x * φ x) volume := (hf.mul hφ.1.continuous).integrable_of_hasCompactSupport hφ.2.mul_left
    have k0 : Integrable (fun x => f0 x * φ x) volume := (s0.continuous.mul hφ.1.continuous).integrable_of_hasCompactSupport hφ.2.mul_left
    refine ⟨by rw [eq1]; exact (a1.add b1).add c1, ?_⟩
    have ab : Integrable (fun x => inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x) + inner ℝ (K.Df (p x)) (gradient φ x)) volume := a1.add b1
    rw [eq1, integral_add ab c1, integral_add a1 b1, a2, b2, d]
    simp only [sub_mul]
    rw [integral_sub k1 k0]; ring
  · rw [e]; exact qm
  · rw [e]; exact qu
  · have ha := K.a0_pos
    have hc := K.c_pos
    have hfin := qm.1.finite.const_mul (8 * (K.a0 ^ 2 / K.c))
    have hcont : Continuous fun y : Space => ‖y‖ ^ 3 / (K.a0 + ‖y‖) :=
      (continuous_norm.pow 3).div (continuous_const.add continuous_norm) fun y => by positivity
    simp only [add_sub_cancel_left]
    apply hfin.mono' (hcont.comp_aestronglyMeasurable qm.1.meas)
    refine Eventually.of_forall fun x => ?_
    have hb := Spine4.S2b.formB_bregman_lower K (p x) (q x)
    have hn := norm_nonneg (q x)
    rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    have h1 : ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ≤ 8 * ((‖q x‖ / 2) ^ 3 / (K.a0 + ‖q x‖ / 2)) := by
      rw [mul_div_assoc', div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [pow_nonneg hn 3, pow_nonneg hn 4]
    have h2 : 8 * ((‖q x‖ / 2) ^ 3 / (K.a0 + ‖q x‖ / 2)) = 8 * (K.a0 ^ 2 / K.c) * (K.c / K.a0 ^ 2 * ((‖q x‖ / 2) ^ 3 / (K.a0 + ‖q x‖ / 2))) := by
      field_simp
    exact h1.trans (h2.le.trans (mul_le_mul_of_nonneg_left hb (by positivity)))

/-- the same, from the proved parts -/
abbrev FEX1.tied (K : SOB1.Coef) := FEX1.tied_of_parts FEX1.A1.vectorSource FEX1.A23.roundReference FEX1.B.hasPotential K
#print axioms FEX1.tied
