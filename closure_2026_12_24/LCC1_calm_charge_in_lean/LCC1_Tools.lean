import LCC1_Push
/-! Tools for the action: slopes, test functions, integrals, and the energy of the push between its tangent and a parabola. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC1
open Par

/-! ### slopes of Lipschitz and of test functions -/
lemma grad_meas (f : Space → ℝ) : Measurable (gradient f) := by
  have : gradient f = (InnerProductSpace.toDual ℝ Space).symm ∘ fderiv ℝ f := rfl
  rw [this]; exact (InnerProductSpace.toDual ℝ Space).symm.continuous.measurable.comp (measurable_fderiv ℝ f)

lemma grad_norm (f : Space → ℝ) (x : Space) : ‖gradient f x‖ = ‖fderiv ℝ f x‖ := (InnerProductSpace.toDual ℝ Space).symm.norm_map _

lemma grad_bound {K : NNReal} {f : Space → ℝ} (h : LipschitzWith K f) (x : Space) : ‖gradient f x‖ ≤ K := by
  rw [grad_norm]; exact norm_fderiv_le_of_lipschitz ℝ h

lemma Par.Test.diff {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : Space → F} (h : Test f) : Differentiable ℝ f := h.1.differentiable (by simp)

lemma Par.Test.grad_cont {f : Space → ℝ} (h : Test f) : Continuous (gradient f) :=
  (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (h.1.continuous_fderiv (by simp))

lemma grad_support (f : Space → ℝ) : tsupport (gradient f) ⊆ tsupport f := by
  have : Function.support (gradient f) ⊆ Function.support (fderiv ℝ f) := fun x hx => by
    intro z; apply hx; change (InnerProductSpace.toDual ℝ Space).symm (fderiv ℝ f x) = 0; rw [z, map_zero]
  exact (closure_mono this).trans (tsupport_fderiv_subset ℝ)

lemma Par.Test.grad_supp {f : Space → ℝ} (h : Test f) : HasCompactSupport (gradient f) := h.2.mono' ((subset_tsupport _).trans (grad_support f))

lemma Par.Test.grad_int {f : Space → ℝ} (h : Test f) : Integrable (gradient f) := h.grad_cont.integrable_of_hasCompactSupport h.grad_supp

lemma grad_add {f g : Space → ℝ} {x : Space} (t : ℝ) (hf : DifferentiableAt ℝ f x) (hg : DifferentiableAt ℝ g x) :
    gradient (fun z => f z + t * g z) x = gradient f x + t • gradient g x := by
  apply HasGradientAt.gradient
  rw [hasGradientAt_iff_hasFDerivAt, map_add, map_smul]
  exact hf.hasGradientAt.hasFDerivAt.add (hg.hasGradientAt.hasFDerivAt.const_mul t)

lemma int_inner {P V : Space → Space} (hP : Measurable P) {B : ℝ} (hB : ∀ x, ‖P x‖ ≤ B) (hV : Integrable V) : Integrable fun x => ⟪P x, V x⟫ := by
  refine (hV.norm.const_mul B).mono' (hP.aestronglyMeasurable.inner hV.1) (ae_of_all _ fun x => ?_)
  exact (norm_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right (hB x) (norm_nonneg _))

lemma int_mul {r f : Space → ℝ} (hr : LocallyIntegrable r) (hf : Test f) : Integrable fun x => r x * f x :=
  hr.integrable_smul_right_of_hasCompactSupport hf.1.continuous hf.2

/-- a function that starts as t A up to t^2 has the slope A -/
lemma start {F : ℝ → ℝ} {A B : ℝ} (h : ∀ t, |F t - t * A| ≤ B * t ^ 2) : HasDerivAt F A 0 := by
  have F0 : F 0 = 0 := by have := h 0; simp at this; exact this
  rw [hasDerivAt_iff_isLittleO_nhds_zero]
  have : (fun t : ℝ => F (0 + t) - F 0 - t • A) =O[𝓝 0] fun t : ℝ => t ^ 2 :=
    Asymptotics.IsBigO.of_bound B (Eventually.of_forall fun t => by
      rw [zero_add, F0, sub_zero, smul_eq_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (sq_nonneg t)]; exact h t)
  exact this.trans_isLittleO (by simpa using Asymptotics.isLittleO_pow_id (𝕜 := ℝ) one_lt_two)

/-- the first-order part of an integral whose rest is of second order -/
lemma lin_start {F : ℝ → ℝ} {a q : Space → ℝ} {R : ℝ → Space → ℝ} (ia : Integrable a) (iq : Integrable q) (iR : ∀ t, Integrable (R t))
    (bR : ∀ t x, |R t x| ≤ q x * t ^ 2) (h : ∀ t, F t = ∫ x, (t * a x - R t x)) : HasDerivAt F (∫ x, a x) 0 := by
  refine start (B := ∫ x, q x) fun t => ?_
  rw [h t, integral_sub (ia.const_mul t) (iR t), integral_const_mul, sub_right_comm, sub_self, zero_sub, abs_neg, ← integral_mul_const]
  exact abs_integral_le_integral_abs.trans (integral_mono (iR t).abs (iq.mul_const _) (bR t))

lemma vec_zero {V : Space → Space} (hV : LocallyIntegrable V) (h : ∀ Q, Test Q → ∫ x, ⟪Q x, V x⟫ = 0) : ∀ᵐ x, V x = 0 := by
  refine ae_eq_zero_of_integral_contDiff_smul_eq_zero hV fun g g1 g2 => ?_
  have hi : Integrable fun x => g x • V x := hV.integrable_smul_left_of_hasCompactSupport g1.continuous g2
  refine ext_inner_left ℝ fun e => ?_
  rw [← integral_inner hi, inner_zero_right, ← h (fun x => g x • e) ⟨g1.smul contDiff_const, g2.smul_right⟩]
  exact integral_congr_ae (ae_of_all _ fun x => by simp only [real_inner_smul_left, real_inner_smul_right])

lemma loc_of_bound {V : Space → Space} (hV : Measurable V) {B : ℝ} (hB : ∀ x, ‖V x‖ ≤ B) : LocallyIntegrable V :=
  have h : LocallyIntegrable (fun _ : Space => B) (volume : Measure Space) := locallyIntegrable_const B
  h.mono hV.aestronglyMeasurable (ae_of_all _ fun x => (hB x).trans (le_abs_self B))

lemma loc_abs {r : Space → ℝ} (hr : LocallyIntegrable r) (B : ℝ) : LocallyIntegrable fun x => |r x| * B :=
  (hr.smul B).mono (hr.aestronglyMeasurable.norm.mul_const B) (ae_of_all _ fun x => by
    simp only [Pi.smul_apply, smul_eq_mul, norm_mul, Real.norm_eq_abs, abs_abs]; rw [mul_comm])

/-! ### the energy of the push lies above its tangent and below a parabola -/
namespace Par
variable (c : Par)

lemma W_tangent {r s : ℝ} : c.slope r * (s - r) ≤ c.W s - c.W r := by
  have e : c.W s - c.W r = ∫ u in r..s, c.slope u := by
    unfold W; exact intervalIntegral.integral_interval_sub_left (c.slope_cont.intervalIntegrable _ _) (c.slope_cont.intervalIntegrable _ _)
  rw [e]
  rcases le_total r s with h | h
  · have : ∫ _ in r..s, c.slope r ≤ ∫ u in r..s, c.slope u :=
      intervalIntegral.integral_mono_on h (continuous_const.intervalIntegrable _ _) (c.slope_cont.intervalIntegrable r s) fun u hu => c.slope_mono hu.1
    rw [intervalIntegral.integral_const, smul_eq_mul] at this; linarith
  · have : ∫ u in s..r, c.slope u ≤ ∫ _ in s..r, c.slope r :=
      intervalIntegral.integral_mono_on h (c.slope_cont.intervalIntegrable s r) (continuous_const.intervalIntegrable _ _) fun u hu => c.slope_mono hu.2
    rw [intervalIntegral.integral_const, smul_eq_mul] at this; rw [intervalIntegral.integral_symm]; linarith

lemma W_below (P Q : Space) : ⟪c.w P, Q - P⟫ ≤ c.W ‖Q‖ - c.W ‖P‖ := by
  refine le_trans ?_ c.W_tangent
  rw [inner_sub_right, inner_w_self, mul_sub]
  have := real_inner_le_norm (c.w P) Q; rw [norm_w] at this; linarith

lemma W_parabola (P Q : Space) (t : ℝ) : |c.W ‖P + t • Q‖ - c.W ‖P‖ - t * ⟪c.w P, Q⟫| ≤ c.K * ‖Q‖ ^ 2 * t ^ 2 := by
  have h1 := c.W_below P (P + t • Q)
  have h2 := c.W_below (P + t • Q) P
  have e1 : P + t • Q - P = t • Q := by module
  have e2 : P - (P + t • Q) = -(t • Q) := by module
  rw [e1, real_inner_smul_right] at h1
  rw [e2, inner_neg_right, real_inner_smul_right] at h2
  have l := c.w_lip.dist_le_mul (P + t • Q) P
  rw [dist_eq_norm, dist_eq_norm, e1, Real.coe_toNNReal _ c.K_pos.le] at l
  have h3 := (real_inner_le_norm (c.w (P + t • Q) - c.w P) (t • Q)).trans (mul_le_mul_of_nonneg_right l (norm_nonneg _))
  rw [inner_sub_left, real_inner_smul_right, real_inner_smul_right, norm_smul, Real.norm_eq_abs] at h3
  have e3 : c.K * (|t| * ‖Q‖) * (|t| * ‖Q‖) = c.K * ‖Q‖ ^ 2 * t ^ 2 := by rw [← sq_abs t]; ring
  rw [e3] at h3
  rw [abs_of_nonneg (by linarith)]; linarith

lemma W_cont : Continuous c.W := continuous_iff_continuousAt.2 fun p => (c.W_deriv p).continuousAt

end Par
end LCC1
