import FEX4_Smooth
import Mathlib

/-! FEX5, how smooth: C^2 is not true in general. At the centre of a round smooth body with matter there, the field is continuous but not differentiable,
so the potential of such a body is C^1 and not C^2. (On paper the field's size goes like the square root of the distance there; that is not stated in Lean.) -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX5.Sh
open Astra63.Gap (Space)
open FEX1.A23

lemma A_zero (f : Space → ℝ) : A f 0 = f 0 / 3 := by
  simp only [A, smul_zero, intervalIntegral.integral_mul_const, integral_pow]; norm_num; ring

/-- the field of a round body is not differentiable at its centre when there is matter -/
lemma P_not_diff (K : SOB1.Coef) {f : Space → ℝ} (hf : Continuous f) (h0 : ∀ x, 0 ≤ f x) (hp : 0 < f 0) : ¬ DifferentiableAt ℝ (P K f) 0 := by
  intro hd
  have ha := K.a0_pos
  have hc := K.c_pos
  set d := 2 * K.c / K.a0 ^ 2 with hdd
  have hd0 : 0 < d := by positivity
  have hP0 : P K f 0 = 0 := by simp [P]
  obtain ⟨C, hC⟩ := hd.hasFDerivAt.isBigO_sub.bound
  have hA : ∀ᶠ x in 𝓝 (0 : Space), f 0 / 6 < A f x :=
    (A_continuous hf).continuousAt.eventually_const_lt (by rw [A_zero]; linarith)
  -- on a small ball: d |p|^2/(a0+|p|) = |x| A >= |x| f0/6 while |p| <= C |x|
  have key : ∀ᶠ x in 𝓝 (0 : Space), ‖x‖ * (f 0 / 6) ≤ d / K.a0 * (|C| * ‖x‖) ^ 2 := by
    filter_upwards [hC, hA] with x h1 h2
    rw [hP0, sub_zero, sub_zero] at h1
    have h3 : ‖P K f x‖ ≤ |C| * ‖x‖ := h1.trans (mul_le_mul_of_nonneg_right (le_abs_self C) (norm_nonneg _))
    have h4 := congrArg norm (Df_P K h0 x)
    rw [Df_eq, norm_smul, norm_smul, Real.norm_of_nonneg (by positivity), Real.norm_of_nonneg (A_nonneg h0 x)] at h4
    have h5 : d * (‖P K f x‖ / (K.a0 + ‖P K f x‖)) * ‖P K f x‖ ≤ d / K.a0 * ‖P K f x‖ ^ 2 := by
      have : ‖P K f x‖ / (K.a0 + ‖P K f x‖) ≤ ‖P K f x‖ / K.a0 := div_le_div_of_nonneg_left (norm_nonneg _) ha (by linarith [norm_nonneg (P K f x)])
      calc _ ≤ d * (‖P K f x‖ / K.a0) * ‖P K f x‖ := by gcongr
        _ = _ := by ring
    calc ‖x‖ * (f 0 / 6) ≤ A f x * ‖x‖ := by rw [mul_comm]; exact mul_le_mul_of_nonneg_right h2.le (norm_nonneg _)
      _ ≤ d / K.a0 * ‖P K f x‖ ^ 2 := h4 ▸ h5
      _ ≤ _ := by gcongr
  obtain ⟨r, hr, hb⟩ := Metric.eventually_nhds_iff.1 key
  -- take x = t e0 with t small
  set B := d / K.a0 * |C| ^ 2 with hB
  have hB0 : 0 ≤ B := by positivity
  let t := min (r / 2) (f 0 / (12 * (B + 1)))
  have ht : 0 < t := lt_min (by linarith) (by positivity)
  have hn : ‖t • e0‖ = t := by rw [norm_smul, e0_norm, mul_one, Real.norm_of_nonneg ht.le]
  have h := hb (y := t • e0) (by rw [dist_zero_right, hn]; exact (min_le_left _ _).trans_lt (by linarith))
  rw [hn] at h
  have h1 : t * (f 0 / 6) ≤ t * (B * t) := by calc _ ≤ _ := h
                                              _ = _ := by rw [hB]; ring
  have h2 := le_of_mul_le_mul_left h1 ht
  have h3 : B * t ≤ (B + 1) * (f 0 / (12 * (B + 1))) := mul_le_mul (by linarith) (min_le_right _ _) ht.le (by linarith)
  have h4 : (B + 1) * (f 0 / (12 * (B + 1))) = f 0 / 12 := by field_simp
  linarith

/-- the one continuous field of a round smooth body with matter at its centre is not differentiable there -/
theorem not_C2 (K : SOB1.Coef) (f : Space → ℝ) (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) (h0 : ∀ x, 0 ≤ f x)
    (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) (hp : 0 < f 0) (g : Space → Space) (hg : FEX2.Isolated K f g) (hgc : Continuous g) : ¬ DifferentiableAt ℝ g 0 := by
  have hS : FEX1.Solves K f (P K f) := fun φ hφ => by simp_rw [Df_P K h0]; exact flux_weak hf hc hφ
  have hI : FEX2.Isolated K f (P K f) := by
    refine ⟨⟨_, P_potential K hf.continuous h0 hr⟩, hS, f, P K f, ⟨hf, hc, h0, hr, rfl, P_round K hf.continuous h0 hr, hS⟩, ?_⟩
    have : Astra63.Gap.energy K (P K f) (fun x => P K f x - P K f x) = fun _ => (0 : ℝ) := by
      funext x; simp [Astra63.Gap.energy, Spine4.S2b.formBBregman]
    rw [this]; exact MeasureTheory.integrable_zero _ _ _
  obtain ⟨g0, -, hu⟩ := FEX2.oneField K f hf.continuous hc h0
  rw [FEX4.C.eq_of_continuous (P_continuous K hf.continuous h0) hgc ((hu g hg).trans (hu _ hI).symm)]
  exact P_not_diff K hf.continuous h0 hp

/-- so no potential of that field is twice continuously differentiable -/
theorem no_C2_potential (K : SOB1.Coef) (f : Space → ℝ) (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) (h0 : ∀ x, 0 ≤ f x)
    (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) (hp : 0 < f 0) (u : Space → ℝ) (hg : FEX2.Isolated K f fun x => gradient (𝕜 := ℝ) u x) : ¬ ContDiff ℝ 2 u := by
  intro hu
  have h1 : ContDiff ℝ 1 fun x => gradient (𝕜 := ℝ) u x :=
    (InnerProductSpace.toDual ℝ Space).symm.toContinuousLinearEquiv.contDiff.comp (hu.fderiv_right (m := 1) (by norm_num))
  exact not_C2 K f hf hc h0 hr hp _ hg h1.continuous ((h1.differentiable (by norm_num)) 0)
end FEX5.Sh
#print axioms FEX5.Sh.not_C2
#print axioms FEX5.Sh.no_C2_potential
