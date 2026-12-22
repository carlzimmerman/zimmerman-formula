import FEX2_Statement
import Mathlib

noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff ENNReal

/-! FEX2, part P: a Poincare inequality for the energy's own growth G(t) = t^3/(a+t) + s t^2, with the constant 64 for every ball, a and s.
Route: Jensen along segments (by the tangent line of G), substitution in the double integral, first moment method. -/
namespace FEX2.P
open Astra63.Gap (Space)

/-- the growth function -/
def G (a s t : ℝ) : ℝ := N a t + s * t ^ 2

lemma G_nonneg {a s t : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) : 0 ≤ G a s t := by
  unfold G N; positivity

/-- G lies above each of its tangent lines -/
lemma G_tangent {a s u : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (hu : 0 ≤ u) :
    ∃ k : ℝ, 0 ≤ k ∧ ∀ t, 0 ≤ t → G a s u + k * (t - u) ≤ G a s t := by
  refine ⟨(3 * a * u ^ 2 + 2 * u ^ 3) / (a + u) ^ 2 + 2 * s * u, by positivity, fun t ht => ?_⟩
  have h1 : a + t ≠ 0 := by positivity
  have h2 : a + u ≠ 0 := by positivity
  have key : G a s t - (G a s u + ((3 * a * u ^ 2 + 2 * u ^ 3) / (a + u) ^ 2 + 2 * s * u) * (t - u)) =
      (t - u) ^ 2 * (a ^ 2 * t + 2 * a ^ 2 * u + a * u ^ 2 + 2 * a * u * t + u ^ 2 * t) / ((a + t) * (a + u) ^ 2)
        + s * (t - u) ^ 2 := by
    unfold G N; field_simp; ring
  have : 0 ≤ (t - u) ^ 2 * (a ^ 2 * t + 2 * a ^ 2 * u + a * u ^ 2 + 2 * a * u * t + u ^ 2 * t) / ((a + t) * (a + u) ^ 2)
        + s * (t - u) ^ 2 := by positivity
  linarith

lemma G_mono {a s t u : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) (h : t ≤ u) : G a s t ≤ G a s u := by
  obtain ⟨k, hk, H⟩ := G_tangent ha hs ht
  nlinarith [H u (ht.trans h), mul_nonneg hk (sub_nonneg.2 h)]

lemma G_two {a s t : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) : G a s (2 * t) ≤ 8 * G a s t := by
  have h : (2 * t) ^ 3 / (a + 2 * t) ≤ (2 * t) ^ 3 / (a + t) :=
    div_le_div_of_nonneg_left (by positivity) (by positivity) (by linarith)
  have h2 : (2 * t) ^ 3 / (a + t) = 8 * (t ^ 3 / (a + t)) := by ring
  unfold G N
  nlinarith [mul_nonneg hs (sq_nonneg t)]

lemma G_cont {X : Type*} [TopologicalSpace X] {a s : ℝ} (ha : 0 < a) {f : X → ℝ} (hf : Continuous f) (h0 : ∀ x, 0 ≤ f x) :
    Continuous fun x => G a s (f x) := by
  unfold G N
  exact ((hf.pow 3).div (continuous_const.add hf) fun x => (add_pos_of_pos_of_nonneg ha (h0 x)).ne').add
    (continuous_const.mul (hf.pow 2))

lemma seg {φ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) {a s R : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (hR : 0 < R) {x y : Space}
    (hxy : ‖x - y‖ ≤ 2 * R) : ENNReal.ofReal (G a s (|φ x - φ y| / R)) ≤
      ∫⁻ t in Icc (0:ℝ) 1, ENNReal.ofReal (8 * G a s ‖fderiv ℝ φ ((1 - t) • y + t • x)‖) := by
  have hc : Continuous fun t : ℝ => fderiv ℝ φ ((1 - t) • y + t • x) :=
    (hφ.continuous_fderiv (by simp)).comp (by fun_prop)
  have hd (t : ℝ) : HasDerivAt (fun t : ℝ => φ ((1 - t) • y + t • x))
      (fderiv ℝ φ ((1 - t) • y + t • x) (x - y)) t := by
    have h1 : HasDerivAt (fun t : ℝ => (1 - t) • y + t • x) (x - y) t := by
      have := (((hasDerivAt_id t).const_sub 1).smul_const y).add ((hasDerivAt_id t).smul_const x)
      exact this.congr_deriv (by rw [neg_one_smul, one_smul]; abel)
    exact ((hφ.differentiable (by simp)) _).hasFDerivAt.comp_hasDerivAt t h1
  have hF := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := 1) (fun t _ => hd t)
    ((hc.clm_apply continuous_const).intervalIntegrable _ _)
  simp only [sub_self, zero_smul, one_smul, zero_add, sub_zero, add_zero] at hF
  rw [intervalIntegral.integral_of_le zero_le_one, ← integral_Icc_eq_integral_Ioc] at hF
  have : IsProbabilityMeasure (volume.restrict (Icc (0:ℝ) 1)) := ⟨by simp⟩
  have hI {f : ℝ → ℝ} (hf : Continuous f) : Integrable f (volume.restrict (Icc (0:ℝ) 1)) :=
    hf.continuousOn.integrableOn_compact isCompact_Icc
  set w : ℝ → ℝ := fun t => ‖fderiv ℝ φ ((1 - t) • y + t • x)‖ with hw
  have hwc : Continuous w := hc.norm
  have hw0 (t : ℝ) : 0 ≤ w t := norm_nonneg _
  set u : ℝ := ∫ t in Icc (0:ℝ) 1, 2 * w t with hu
  have hu0 : 0 ≤ u := integral_nonneg fun t => mul_nonneg two_pos.le (hw0 t)
  have h1 : |φ x - φ y| / R ≤ u := by
    rw [div_le_iff₀ hR, ← hF, hu, ← integral_mul_const, ← Real.norm_eq_abs]
    refine norm_integral_le_of_norm_le (hI (by fun_prop)) (Eventually.of_forall fun t => ?_)
    refine (ContinuousLinearMap.le_opNorm _ _).trans ?_
    have := mul_le_mul_of_nonneg_left hxy (hw0 t)
    show w t * ‖x - y‖ ≤ 2 * w t * R
    linarith
  have hGc : Continuous fun t => G a s (w t) := G_cont ha hwc hw0
  have h2 : G a s u ≤ ∫ t in Icc (0:ℝ) 1, 8 * G a s (w t) := by
    obtain ⟨k, hk, H⟩ := G_tangent ha hs hu0
    have h3 : ∫ t in Icc (0:ℝ) 1, (G a s u + k * (2 * w t - u)) = G a s u := by
      rw [integral_add (integrable_const _) (hI (by fun_prop)), integral_const_mul,
        integral_sub (hI (by fun_prop)) (integrable_const _), ← hu]
      simp
    rw [← h3]
    exact integral_mono (hI (by fun_prop)) (hI (by fun_prop)) fun t =>
      (H _ (mul_nonneg two_pos.le (hw0 t))).trans (G_two ha hs (hw0 t))
  rw [← ofReal_integral_eq_lintegral_ofReal (hI (by fun_prop))
    (Eventually.of_forall fun t => mul_nonneg (by norm_num) (G_nonneg ha hs (hw0 t)))]
  exact ENNReal.ofReal_le_ofReal ((G_mono ha hs (by positivity) h1).trans h2)

lemma half {G : Space → ℝ≥0∞} (hG : Measurable G) {R s : ℝ} (hs : 1/2 ≤ s) (hs1 : s ≤ 1) {a : Space}
    (ha : a ∈ ball (0:Space) R) :
    ∫⁻ x in ball (0:Space) R, G ((1 - s) • a + s • x) ≤ 8 * ∫⁻ z in ball (0:Space) R, G z := by
  have h0 : s ≠ 0 := by linarith
  have hI : Measurable ((ball (0:Space) R).indicator G) := hG.indicator measurableSet_ball
  calc _ ≤ ∫⁻ x, (ball (0:Space) R).indicator G ((1 - s) • a + s • x) := by
        rw [← lintegral_indicator measurableSet_ball]
        apply lintegral_mono
        intro x
        by_cases hx : x ∈ ball (0:Space) R
        · have := (convex_ball (0:Space) R) ha hx (by linarith : 0 ≤ 1 - s) (by linarith : 0 ≤ s) (by ring)
          simp only [indicator_of_mem hx, indicator_of_mem this, le_refl]
        · simp only [indicator_of_notMem hx, zero_le]
    _ = ∫⁻ z, (ball (0:Space) R).indicator G ((1 - s) • a + z) ∂(Measure.map (s • ·) volume) :=
        (lintegral_map (hI.comp (measurable_const_add _)) (measurable_const_smul s)).symm
    _ = ENNReal.ofReal |(s ^ 3)⁻¹| * ∫⁻ z in ball (0:Space) R, G z := by
        rw [Measure.map_addHaar_smul _ h0, lintegral_smul_measure,
          lintegral_add_left_eq_self (fun z => (ball (0:Space) R).indicator G z),
          lintegral_indicator measurableSet_ball]
        simp
    _ ≤ _ := by
        apply mul_le_mul_left
        rw [show (8:ℝ≥0∞) = ENNReal.ofReal 8 by simp]
        apply ENNReal.ofReal_le_ofReal
        have h8 : 1/8 ≤ s ^ 3 := by
          have := pow_le_pow_left₀ (by norm_num) hs 3
          norm_num at this ⊢; exact this
        rw [abs_of_nonneg (by positivity)]
        calc _ ≤ (1/8 : ℝ)⁻¹ := inv_anti₀ (by norm_num) h8
          _ = 8 := by norm_num

lemma dbl {φ : Space → ℝ} (hφ : ContDiff ℝ 1 φ) {a s R : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (hR : 0 < R) :
    ∫⁻ x in ball (0:Space) R, ∫⁻ y in ball (0:Space) R, ENNReal.ofReal (G a s (|φ x - φ y| / R)) ≤
      8 * (∫⁻ z in ball (0:Space) R, ENNReal.ofReal (8 * G a s ‖fderiv ℝ φ z‖)) * volume (ball (0:Space) R) := by
  set B := ball (0:Space) R
  set D : Space → ℝ≥0∞ := fun z => ENNReal.ofReal (8 * G a s ‖fderiv ℝ φ z‖) with hD
  have hDc : Continuous D := ENNReal.continuous_ofReal.comp
    (continuous_const.mul (G_cont ha (hφ.continuous_fderiv (by simp)).norm fun _ => norm_nonneg _))
  have hJ (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) :
      ∫⁻ x in B, ∫⁻ y in B, D ((1 - t) • y + t • x) ≤ 8 * (∫⁻ z in B, D z) * volume B := by
    rcases le_total (1/2) t with h | h
    · rw [lintegral_lintegral_swap (by
        apply Measurable.aemeasurable
        exact (hDc.comp (by fun_prop : Continuous fun p : Space × Space => (1 - t) • p.2 + t • p.1)).measurable)]
      refine (setLIntegral_mono measurable_const fun y hy => half hDc.measurable h ht.2 hy).trans ?_
      rw [setLIntegral_const]
    · refine (setLIntegral_mono measurable_const fun x hx => (?_ : _ ≤ 8 * ∫⁻ z in B, D z)).trans ?_
      · have := half hDc.measurable (by linarith : 1/2 ≤ 1 - t) (by linarith [ht.1]) hx
        simpa only [sub_sub_cancel, add_comm] using this
      · rw [setLIntegral_const]
  have hm3 : Continuous fun p : Space × (Space × ℝ) => D ((1 - p.2.2) • p.2.1 + p.2.2 • p.1) :=
    hDc.comp (by fun_prop)
  calc _ ≤ ∫⁻ x in B, ∫⁻ y in B, ∫⁻ t in Icc (0:ℝ) 1, D ((1 - t) • y + t • x) := by
        refine setLIntegral_mono' measurableSet_ball fun x hx => setLIntegral_mono' measurableSet_ball fun y hy => ?_
        refine seg hφ ha hs hR ?_
        have h1 := mem_ball_zero_iff.1 hx
        have h2 := mem_ball_zero_iff.1 hy
        linarith [norm_sub_le x y]
    _ = ∫⁻ t in Icc (0:ℝ) 1, ∫⁻ x in B, ∫⁻ y in B, D ((1 - t) • y + t • x) := by
        have h1 (x : Space) : ∫⁻ y in B, ∫⁻ t in Icc (0:ℝ) 1, D ((1 - t) • y + t • x) =
            ∫⁻ t in Icc (0:ℝ) 1, ∫⁻ y in B, D ((1 - t) • y + t • x) :=
          lintegral_lintegral_swap (hm3.comp (by fun_prop : Continuous fun p : Space × ℝ => (x, p))).measurable.aemeasurable
        simp_rw [h1]
        apply lintegral_lintegral_swap
        apply Measurable.aemeasurable
        exact Measurable.lintegral_prod_right'
          (f := fun p : (Space × ℝ) × Space => D ((1 - p.1.2) • p.2 + p.1.2 • p.1.1))
          (hDc.comp (by fun_prop)).measurable
    _ ≤ _ := by
        refine (setLIntegral_mono' measurableSet_Icc hJ).trans ?_
        rw [setLIntegral_const]; simp

theorem modularPoincare : FEX2.ModularPoincare := by
  refine ⟨64, by norm_num, fun a s R ha hs hR φ hφ => ?_⟩
  have hB0 : volume (ball (0:Space) R) ≠ 0 := (measure_ball_pos _ _ hR).ne'
  have hB1 : volume (ball (0:Space) R) ≠ ⊤ := measure_ball_lt_top.ne
  have hφc := hφ.continuous
  have hFc : Continuous fun p : Space × Space => ENNReal.ofReal (G a s (|φ p.1 - φ p.2| / R)) :=
    ENNReal.continuous_ofReal.comp (G_cont ha (by fun_prop) fun _ => by positivity)
  obtain ⟨y, -, hy⟩ := exists_le_setLAverage hB0 hB1
    (f := fun x => ∫⁻ y in ball (0:Space) R, ENNReal.ofReal (G a s (|φ x - φ y| / R)))
    (Measurable.lintegral_prod_right' hFc.measurable).aemeasurable
  have hI {f : Space → ℝ} (hf : Continuous f) : Integrable f (volume.restrict (ball (0:Space) R)) :=
    (hf.continuousOn.integrableOn_compact (isCompact_closedBall 0 R)).mono_set ball_subset_closedBall
  have hgr (x : Space) : ‖gradient φ x‖ = ‖fderiv ℝ φ x‖ := by simp [gradient]
  have hgc : Continuous fun x => G a s ‖fderiv ℝ φ x‖ :=
    G_cont ha (hφ.continuous_fderiv (by simp)).norm fun _ => norm_nonneg _
  have hlc : Continuous fun x => G a s (|φ x - φ y| / R) := G_cont ha (by fun_prop) fun _ => by positivity
  refine ⟨φ y, ?_⟩
  simp_rw [hgr]
  change ∫ x in ball (0:Space) R, G a s (|φ x - φ y| / R) ≤ 64 * ∫ x in ball (0:Space) R, G a s ‖fderiv ℝ φ x‖
  have hr0 : 0 ≤ ∫ x in ball (0:Space) R, G a s ‖fderiv ℝ φ x‖ :=
    integral_nonneg fun x => G_nonneg ha hs (norm_nonneg _)
  rw [← ENNReal.ofReal_le_ofReal_iff (by positivity), ofReal_integral_eq_lintegral_ofReal (hI hlc)
    (Eventually.of_forall fun x => G_nonneg ha hs (by positivity))]
  simp_rw [abs_sub_comm _ (φ y)]
  refine hy.trans ?_
  rw [setLAverage_eq]
  refine (ENNReal.div_le_of_le_mul (dbl hφ ha hs hR)).trans (le_of_eq ?_)
  rw [← ofReal_integral_eq_lintegral_ofReal (hI (by fun_prop))
    (Eventually.of_forall fun x => mul_nonneg (by norm_num) (G_nonneg ha hs (norm_nonneg _))), integral_const_mul,
    show (8:ℝ≥0∞) = ENNReal.ofReal 8 by simp, ← ENNReal.ofReal_mul (by norm_num)]
  congr 1; ring

end FEX2.P

#print axioms FEX2.P.modularPoincare
