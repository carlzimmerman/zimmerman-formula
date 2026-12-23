import FEX6_Main

/-! FEX6, tests of the statements: a body with a sharp edge is covered, and three altered statements are false. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
open Astra63.Gap (Space)
namespace FEX6.Tw
open FEX2 (Isolated)

/-- a ball of density one with a sharp edge -/
def ballDensity (x : Space) : ℝ := (closedBall (0 : Space) 1).indicator (fun _ => (1 : ℝ)) x

theorem ball_body : Body ballDensity := by
  refine ⟨measurable_const.indicator measurableSet_closedBall, ?_, 1, fun x => ?_⟩
  · exact HasCompactSupport.of_support_subset_isCompact (isCompact_closedBall (0 : Space) 1) Set.support_indicator_subset
  · by_cases h : x ∈ closedBall (0 : Space) 1 <;> simp [ballDensity, h]

lemma ball_nonneg (x : Space) : 0 ≤ ballDensity x := Set.indicator_nonneg (fun _ _ => zero_le_one) x

lemma ball_mass : 0 < ∫ x, ballDensity x := by
  unfold ballDensity
  rw [integral_indicator measurableSet_closedBall, setIntegral_const, smul_eq_mul, mul_one]
  exact ENNReal.toReal_pos (measure_closedBall_pos volume _ one_pos).ne' measure_closedBall_lt_top.ne

/-- its density is not continuous, so FEX5 says nothing about it -/
theorem ball_not_continuous : ¬ Continuous ballDensity := by
  intro h
  have ho : IsOpen (closedBall (0 : Space) 1) := by
    have : closedBall (0 : Space) 1 = ballDensity ⁻¹' Set.Ioi (1 / 2) := by
      ext x
      by_cases hx : x ∈ closedBall (0 : Space) 1
      · simp only [hx, Set.mem_preimage, Set.mem_Ioi, ballDensity, Set.indicator_of_mem hx, true_iff]; norm_num
      · simp only [hx, Set.mem_preimage, Set.mem_Ioi, ballDensity, Set.indicator_of_notMem hx, false_iff]; norm_num
    rw [this]; exact isOpen_Ioi.preimage h
  rcases isClopen_iff.1 ⟨isClosed_closedBall, ho⟩ with h1 | h1
  · exact (Set.nonempty_iff_ne_empty.1 ⟨0, mem_closedBall_self zero_le_one⟩) h1
  · have h2 : (2 : ℝ) • FEX5.e 0 ∈ closedBall (0 : Space) 1 := h1 ▸ Set.mem_univ _
    rw [mem_closedBall_zero_iff, norm_smul] at h2
    have : ‖FEX5.e 0‖ = 1 := by simp [FEX5.e]
    rw [this] at h2; norm_num at h2

lemma flat_pos (K : SOB1.Coef) {M : ℝ} (hM : 0 < M) : 0 < flat K M := by
  have := K.a0_pos; have := K.c_pos; have := Real.pi_pos
  unfold flat d; positivity

/-- the points t e0 run off to infinity -/
lemma ray : Tendsto (fun n : ℕ => ((n : ℝ) + 1) • FEX5.e 0) atTop (cocompact Space) := by
  rw [← Metric.cobounded_eq_cocompact, ← tendsto_norm_atTop_iff_cobounded]
  have : ∀ n : ℕ, ‖((n : ℝ) + 1) • FEX5.e 0‖ = n + 1 := fun n => by
    rw [norm_smul, show ‖FEX5.e 0‖ = 1 by simp [FEX5.e], mul_one, Real.norm_of_nonneg (by positivity)]
  simp only [this]
  exact tendsto_atTop_add_const_right _ _ tendsto_natCast_atTop_atTop

lemma ray_unit (n : ℕ) : ‖((n : ℝ) + 1) • FEX5.e 0‖⁻¹ • (((n : ℝ) + 1) • FEX5.e 0) = FEX5.e 0 := by
  rw [norm_smul, show ‖FEX5.e 0‖ = 1 by simp [FEX5.e], mul_one, Real.norm_of_nonneg (by positivity), smul_smul, inv_mul_cancel₀ (by positivity), one_smul]

/-- FALSE: twice the mass inside the root -/
theorem wrong_mass_false (K : SOB1.Coef) : ¬ ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
    Tendsto (fun x : Space => ‖x‖ • g x - flat K (2 * ∫ y, f y) • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0) := by
  intro h
  obtain ⟨g, g1, g2, -⟩ := oneFieldEveryBody_all K ballDensity ball_body ball_nonneg
  have a := (h _ g ball_body ball_nonneg g1 g2).comp ray
  have b := (flatFarAway_all K _ g ball_body ball_nonneg g1 g2).comp ray
  have c := b.sub a
  simp only [Function.comp_def, ray_unit, sub_sub_sub_cancel_left, sub_zero, ← sub_smul] at c
  have h1 := tendsto_nhds_unique c tendsto_const_nhds
  have h2 : FEX5.e 0 ≠ 0 := fun h' => by simpa [FEX5.e] using congrArg norm h'
  rcases smul_eq_zero.1 h1.symm with h3 | h3
  · have hM := ball_mass
    have := K.a0_pos; have := K.c_pos; have := Real.pi_pos
    have : flat K (∫ y, ballDensity y) < flat K (2 * ∫ y, ballDensity y) := by
      unfold flat d
      apply Real.sqrt_lt_sqrt (by positivity)
      apply div_lt_div_of_pos_right _ (by positivity)
      nlinarith
    linarith
  · exact h2 h3

/-- FALSE: one instead of two thirds in the virial -/
theorem wrong_virial_false (K : SOB1.Coef) : ¬ ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
    (∫ x, f x * inner ℝ (g x) x) = 1 * (∫ y, f y) * flat K (∫ y, f y) + ∫ x, excess K (g x) := by
  intro h
  obtain ⟨g, g1, g2, -⟩ := oneFieldEveryBody_all K ballDensity ball_body ball_nonneg
  have a := h _ g ball_body ball_nonneg g1 g2
  have b := (virial_all K _ g ball_body ball_nonneg g1 g2).2.2
  have := mul_pos ball_mass (flat_pos K ball_mass)
  linarith

/-- FALSE: the flux falls faster than 1/|x|^2 -/
theorem wrong_power_false (K : SOB1.Coef) : ¬ ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
    ∃ C : ℝ, ∀ᶠ x : Space in cocompact Space, ‖x‖ ^ 3 * ‖K.Df (g x)‖ ≤ C := by
  intro h
  obtain ⟨g, g1, g2, -⟩ := oneFieldEveryBody_all K ballDensity ball_body ball_nonneg
  obtain ⟨C, hC⟩ := h _ g ball_body ball_nonneg g1 g2
  have b := (fluxFar_all K _ g ball_body ball_nonneg g1 g2).comp ray
  have hx : Tendsto (fun n : ℕ => ((n : ℝ) + 1)) atTop atTop := tendsto_atTop_add_const_right _ _ tendsto_natCast_atTop_atTop
  have z : Tendsto (fun n : ℕ => C * ((n : ℝ) + 1)⁻¹) atTop (𝓝 0) := by simpa using hx.inv_tendsto_atTop.const_mul C
  have s : Tendsto (fun n : ℕ => ‖((n : ℝ) + 1) • FEX5.e 0‖ ^ 2 • K.Df (g (((n : ℝ) + 1) • FEX5.e 0))) atTop (𝓝 0) := by
    apply squeeze_zero_norm' _ z
    filter_upwards [ray.eventually hC] with n hn
    have hp : (0 : ℝ) < (n : ℝ) + 1 := by positivity
    have en : ‖((n : ℝ) + 1) • FEX5.e 0‖ = n + 1 := by
      rw [norm_smul, show ‖FEX5.e 0‖ = 1 by simp [FEX5.e], mul_one, Real.norm_of_nonneg hp.le]
    rw [en] at hn ⊢
    rw [norm_smul, Real.norm_of_nonneg (by positivity), ← div_eq_mul_inv, le_div_iff₀ hp]
    linarith
  have c := s.sub b
  simp only [Function.comp_def, ray_unit, sub_sub_cancel, sub_zero] at c
  have h1 := tendsto_nhds_unique c tendsto_const_nhds
  have h2 : FEX5.e 0 ≠ 0 := fun h' => by simpa [FEX5.e] using congrArg norm h'
  have hM := ball_mass
  have hp := Real.pi_pos
  rcases smul_eq_zero.1 h1.symm with h3 | h3
  · have : 0 < (∫ y, ballDensity y) / (4 * Real.pi) := by positivity
    linarith
  · exact h2 h3
end FEX6.Tw
#print axioms FEX6.Tw.ball_body
#print axioms FEX6.Tw.ball_not_continuous
#print axioms FEX6.Tw.wrong_mass_false
#print axioms FEX6.Tw.wrong_virial_false
#print axioms FEX6.Tw.wrong_power_false
