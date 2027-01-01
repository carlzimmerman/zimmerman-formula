import LCC24_Cone
import LCC24_Rate

/-!
# LCC24, part D: sabotage. Altered targets, each proved FALSE

Nothing in this file is a target. Each theorem starts with "not": it says that a target of this lane stops being true when one word or
number of it is changed. So the targets hang on those words.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24.Altered

open LCC24

noncomputable section

/-- a direction of length one in space -/
def e₁ : Space := EuclideanSpace.single 0 1

theorem e₁_norm : ‖e₁‖ = 1 := by simp [e₁]

theorem scaled_norm {t : ℝ} (ht : 0 ≤ t) : ‖t • e₁‖ = t := by rw [norm_smul, e₁_norm, mul_one, Real.norm_of_nonneg ht]

/-! ## A4 -/

/-- **A4 with the wrong power is false:** the slice with far time T and the pull T/A0, not (T/A0)^2, does not end on p. -/
theorem not_A4_wrong_power : ¬ ∀ T : ℝ, 0 < T → ∀ f : ℝ → ℝ, RoundSlice f → Tendsto f atTop (𝓝 T) →
    (∀ r, 0 < r → pull f r = T / A0) → f 0 = 0 := fun h => by
  have h1 : RoundSlice (prof (4 * A0 - Real.sign 4 * √|(4 : ℝ)| * A0) 4) ∧
      Tendsto (prof (4 * A0 - Real.sign 4 * √|(4 : ℝ)| * A0) 4) atTop (𝓝 (4 * A0)) := round_slices.mpr ⟨4, rfl⟩
  have h2 := h (4 * A0) (mul_pos four_pos A0_pos) _ h1.1 h1.2 fun r hr => by
    rw [prof_pull _ _ hr, mul_div_cancel_right₀ _ A0_pos.ne']
  have h3 : √|(4 : ℝ)| = 2 := by
    rw [abs_of_pos four_pos, show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq two_pos.le]
  rw [prof_centre, h3, Real.sign_of_pos four_pos] at h2
  have := A0_pos
  linarith

/-! ## A5 -/

/-- **A5 with "one" for "two" is false:** without the rule there is not one round even slice at each far time. -/
theorem not_A5_one : ¬ ∀ T : ℝ, 0 < T → ∃! f : ℝ → ℝ, RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ WithoutRule f := fun h => by
  have h1 := without_rule_eq 1
  have h2 : (fun _ : ℝ => (1 : ℝ)) ∈ ({(fun _ => 1), hang 1} : Set (ℝ → ℝ)) := by simp
  have h3 : hang 1 ∈ ({(fun _ => 1), hang 1} : Set (ℝ → ℝ)) := by simp
  rw [← h1] at h2 h3
  exact flat_ne_hang one_ne_zero ((h 1 one_pos).unique h2 h3)

/-- **A5 at the far time of p itself is false:** there the two are one. -/
theorem not_A5_at_zero : ¬ ∀ T : ℝ, {f : ℝ → ℝ | RoundSlice f ∧ Tendsto f atTop (𝓝 T) ∧ WithoutRule f}.ncard = 2 := fun h => by
  have h1 := h 0
  rw [one_at_p] at h1
  omega

/-! ## B1 and B2 -/

/-- **B1 with the wrong sign of A is false.** -/
theorem not_B1_wrong_sign : ¬ ∀ v w : Space, ‖v‖ < 1 → ‖w‖ < 1 → v ≠ w → 0 < ⟪-flux v - -flux w, v - w⟫_ℝ := fun h => by
  have h1 : ‖(1 / 2 : ℝ) • e₁‖ < 1 := by rw [scaled_norm (by norm_num)]; norm_num
  have h2 : ‖(0 : Space)‖ < 1 := by rw [norm_zero]; exact one_pos
  have h3 : (1 / 2 : ℝ) • e₁ ≠ 0 := norm_ne_zero_iff.mp (by rw [scaled_norm (by norm_num)]; norm_num)
  have h4 := h _ _ h1 h2 h3
  have h5 := flux_monotone h1 h2 h3
  rw [inner_sub_left, inner_neg_left, inner_neg_left] at h4
  rw [inner_sub_left] at h5
  linarith

/-- **B1 on the closed ball is false,** whatever values A is given on the unit sphere. -/
theorem not_B1_closed_ball : ¬ ∃ A' : Space → Space, (∀ v, ‖v‖ < 1 → A' v = flux v) ∧
    ∀ v w : Space, ‖v‖ ≤ 1 → ‖w‖ ≤ 1 → v ≠ w → 0 < ⟪A' v - A' w, v - w⟫_ℝ := by
  rintro ⟨A', h1, h2⟩
  set a := ⟪A' e₁, e₁⟫_ℝ with ha
  set b := |a| + 1 with hb
  have hb0 : 0 < b := by positivity
  have hq0 : 0 < 1 + b ^ 2 := by positivity
  have hq := Real.sqrt_pos.mpr hq0
  have hq2 := Real.sq_sqrt hq0.le
  set t := b / √(1 + b ^ 2) with ht
  have ht0 : 0 < t := by positivity
  have ht2 : t ^ 2 = b ^ 2 / (1 + b ^ 2) := by rw [ht, div_pow, hq2]
  have ht1 : t < 1 := by
    have : t ^ 2 < 1 := by rw [ht2, div_lt_one hq0]; linarith
    nlinarith
  have h3 : ‖t • e₁‖ < 1 := by rw [scaled_norm ht0.le]; exact ht1
  have h4 : e₁ ≠ t • e₁ := fun h => by
    have := congrArg norm h
    rw [e₁_norm, scaled_norm ht0.le] at this; linarith
  have h5 := h2 e₁ (t • e₁) e₁_norm.le h3.le h4
  have h6 : √(1 - t ^ 2) = 1 / √(1 + b ^ 2) := by
    rw [ht2, show 1 - b ^ 2 / (1 + b ^ 2) = 1 / (1 + b ^ 2) by field_simp; ring, Real.sqrt_div zero_le_one, Real.sqrt_one]
  have h7 : (√(1 - ‖t • e₁‖ ^ 2))⁻¹ * t = b := by
    rw [scaled_norm ht0.le, h6, ht]; field_simp
  have h8 : e₁ - t • e₁ = (1 - t) • e₁ := by rw [sub_smul, one_smul]
  have h9 : ⟪e₁, e₁⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, e₁_norm]; norm_num
  rw [h1 _ h3, h8, real_inner_smul_right, inner_sub_left, flux, smul_smul, h7, real_inner_smul_left, h9, mul_one] at h5
  have h10 : 0 < a - b := by
    by_contra hc
    push Not at hc
    nlinarith
  linarith [le_abs_self a]

/-- **B2 with the wrong sign of the tangent is false.** -/
theorem not_B2_wrong_sign : ¬ ∀ v w : Space, ‖v‖ < 1 → ‖w‖ ≤ 1 →
    √(1 - ‖w‖ ^ 2) ≤ √(1 - ‖v‖ ^ 2) + ⟪flux v, w - v⟫_ℝ := fun h => by
  have h1 : ‖(1 / 2 : ℝ) • e₁‖ < 1 := by rw [scaled_norm (by norm_num)]; norm_num
  have h2 := h ((1 / 2 : ℝ) • e₁) 0 h1 (by rw [norm_zero]; exact zero_le_one)
  have hq : 0 < √(1 - (1 / 2 : ℝ) ^ 2) := Real.sqrt_pos.mpr (by norm_num)
  have h3 : √(1 - (1 / 2 : ℝ) ^ 2) < 1 := by rw [Real.sqrt_lt' one_pos]; norm_num
  rw [zero_sub, inner_neg_right, flux, real_inner_smul_left, real_inner_self_eq_norm_sq, scaled_norm (by norm_num), norm_zero] at h2
  have h4 : 0 < (√(1 - (1 / 2 : ℝ) ^ 2))⁻¹ * (1 / 2) ^ 2 := by positivity
  have h5 : √(1 - (0 : ℝ) ^ 2) = 1 := by norm_num
  rw [h5] at h2
  linarith

/-! ## B3 and B4 -/

/-- **B3 without the rule is false.** -/
theorem not_B3_without_rule : ¬ ∀ f g : Space → ℝ, Slice {p} f → Slice {p} g → EvenWithoutRule {p} f → EvenWithoutRule {p} g →
    Tendsto (fun x => f x - g x) (cocompact Space) (𝓝 0) → f = g := fun h => by
  obtain ⟨f, g, ⟨f1, f2, f3⟩, ⟨g1, g2, g3⟩, hne, -, -⟩ := gap_in_space one_pos
  exact hne (h f g f1 g1 f2 g2 (by simpa using f3.sub g3))

/-- **B3 without "come together far away" is false.** -/
theorem not_B3_without_far : ¬ ∀ f g : Space → ℝ, Slice {p} f → Slice {p} g → EvenWithRule f → EvenWithRule g → f = g := fun h => by
  have hc : ∀ T : ℝ, {x : Space | (x, T) ∈ ({p} : Set (Space × ℝ))}.Countable := fun T =>
    (countable_singleton (0 : Space)).mono fun x hx => ((passes_p (fun _ => T) x).mp hx).1
  have h1 := h _ _ (flat_is_slice (hc 0)) (flat_is_slice (hc 1)) (flat_is_even 0) (flat_is_even 1)
  exact zero_ne_one (congrFun h1 0)

/-- **B4 turned round is false:** the even slice that obeys the rule has not the least volume. -/
theorem not_B4_least : ¬ ∀ (T : ℝ) (g : Space → ℝ), LipschitzWith 1 g →
    Tendsto (fun x => g x - T) (cocompact Space) (𝓝 0) → Integrable (excess (fun _ => T) g) →
    0 ≤ ∫ x, excess (fun _ => T) g x := fun h => by
  have h1 := hanging_has_less_volume one_ne_zero
  have h2 := h 1 _ (around_slice (hang_slice 1) (hang_centre 1)).lipschitz
    (by simpa using (around_far (hang_far 1)).sub_const 1) h1.1
  linarith [h1.2]

/-! ## C1 and C2 -/

/-- **C1 without the condition at s = 0 is false.** -/
theorem not_C1_without_condition : ¬ ∀ R V N₁ N₂ : ℝ → ℝ, (∀ s, 0 < s → 0 < R s) → (∀ s, 0 < s → 0 ≤ V s) → Rate R V N₁ →
    Rate R V N₂ → ∀ s, 0 < s → N₁ s = N₂ s := fun h => by
  have h1 := h _ _ _ _ (fun s hs => hs) (fun _ _ => le_rfl) (flat_rates 0) (flat_rates 1) 1 one_pos
  norm_num at h1

/-- on a slice that ends at an area radius above zero, R = 1 + s, N = 1 - c/(1 + s) is a rate for every c -/
theorem open_end_rates (c : ℝ) : Rate (fun s => 1 + s) (fun _ => 0) (fun s => 1 - c / (1 + s)) := by
  have hd : ∀ s : ℝ, 0 < s → HasDerivAt (fun s : ℝ => 1 - c / (1 + s)) (c / (1 + s) ^ 2) s := fun s hs => by
    have h0 : (1 : ℝ) + s ≠ 0 := by linarith
    have h1 := ((hasDerivAt_const s c).fun_div ((hasDerivAt_id' s).const_add 1) h0).const_sub 1
    refine h1.congr_deriv ?_
    ring
  refine ⟨⟨fun s hs => (hd s hs).differentiableAt, fun s hs => ?_⟩, ?_⟩
  · have h1 : (fun u : ℝ => (1 + u) ^ 2 * deriv (fun s : ℝ => 1 - c / (1 + s)) u) =ᶠ[𝓝 s] fun _ => c := by
      filter_upwards [lt_mem_nhds hs] with u hu
      have h0 : (1 : ℝ) + u ≠ 0 := by linarith
      rw [(hd u hu).deriv]; field_simp
    refine ((hasDerivAt_const s c).congr_of_eventuallyEq h1).congr_deriv ?_
    ring
  · have h1 : Tendsto (fun s : ℝ => 1 + s) atTop atTop := tendsto_atTop_add_const_left _ _ tendsto_id
    have h2 := (tendsto_const_nhds (x := c)).div_atTop h1
    simpa using h2.const_sub 1

/-- **C1 with the bound alone, without "no pull", is false.** -/
theorem not_C1_bounded_only : ¬ ∀ R V N₁ N₂ : ℝ → ℝ, (∀ s, 0 < s → 0 < R s) → (∀ s, 0 < s → 0 ≤ V s) → Rate R V N₁ →
    Rate R V N₂ → BoundedNear N₁ → BoundedNear N₂ → ∀ s, 0 < s → N₁ s = N₂ s := fun h => by
  have hb : ∀ c : ℝ, 0 ≤ c → c ≤ 1 → BoundedNear fun s => 1 - c / (1 + s) := fun c h0 h1 => by
    refine ⟨1, ?_⟩
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs0 : (0 : ℝ) < s := hs
    have h2 : 0 ≤ c / (1 + s) := by positivity
    have h3 : c / (1 + s) ≤ 1 := (div_le_one (by linarith)).mpr (by linarith)
    rw [abs_le]; constructor <;> linarith
  have h1 := h _ _ _ _ (fun s hs => by linarith) (fun _ _ => le_rfl) (open_end_rates 0) (open_end_rates 1)
    (hb 0 le_rfl zero_le_one) (hb 1 zero_le_one le_rfl) 1 one_pos
  norm_num at h1

/-- **C2 with a V below zero somewhere is false:** N = 1 + 1/(1 + s^2) is a rate without pull in flat space with such a V, and above 1. -/
theorem not_C2_any_sign : ¬ ∀ R V N : ℝ → ℝ, (∀ s, 0 < s → 0 < R s) → Rate R V N → NoPull R N → ∀ s, 0 < s → N s ≤ 1 := fun h => by
  have hd : ∀ s : ℝ, HasDerivAt (fun s : ℝ => 1 + 1 / (1 + s ^ 2)) (-(2 * s) / (1 + s ^ 2) ^ 2) s := fun s => by
    have h0 : (1 : ℝ) + s ^ 2 ≠ 0 := by positivity
    have h1 := ((hasDerivAt_const s (1 : ℝ)).fun_div (((hasDerivAt_id' s).fun_pow 2).const_add 1) h0).const_add 1
    refine h1.congr_deriv ?_
    simp
  have e : (fun u : ℝ => u ^ 2 * deriv (fun s : ℝ => 1 + 1 / (1 + s ^ 2)) u) = fun u => -(2 * u ^ 3) / (1 + u ^ 2) ^ 2 := by
    funext u; rw [(hd u).deriv]; ring
  have hR : Rate (fun s => s) (fun s => (2 * s ^ 2 - 6) / ((1 + s ^ 2) ^ 2 * (2 + s ^ 2))) (fun s => 1 + 1 / (1 + s ^ 2)) := by
    refine ⟨⟨fun s _ => (hd s).differentiableAt, fun s _ => ?_⟩, ?_⟩
    · change HasDerivAt (fun u : ℝ => u ^ 2 * deriv (fun s : ℝ => 1 + 1 / (1 + s ^ 2)) u) _ s
      rw [e]
      have h0 : ((1 : ℝ) + s ^ 2) ^ 2 ≠ 0 := by positivity
      have h1 := ((((hasDerivAt_id' s).fun_pow 3).const_mul 2).fun_neg).fun_div ((((hasDerivAt_id' s).fun_pow 2).const_add 1).fun_pow 2) h0
      refine h1.congr_deriv ?_
      have h2 : (1 : ℝ) + s ^ 2 ≠ 0 := by positivity
      have h3 : (2 : ℝ) + s ^ 2 ≠ 0 := by positivity
      field_simp
      ring
    · have h1 : Tendsto (fun s : ℝ => 1 + s ^ 2) atTop atTop :=
        tendsto_atTop_add_const_left _ _ (tendsto_pow_atTop two_ne_zero)
      have h2 := (tendsto_const_nhds (x := (1 : ℝ))).div_atTop h1
      simpa using h2.const_add 1
  have hN : NoPull (fun s => s) (fun s => 1 + 1 / (1 + s ^ 2)) := by
    change Tendsto (fun u : ℝ => u ^ 2 * deriv (fun s : ℝ => 1 + 1 / (1 + s ^ 2)) u) _ _
    rw [e]
    have h1 : Continuous fun u : ℝ => -(2 * u ^ 3) / (1 + u ^ 2) ^ 2 :=
      Continuous.div (by fun_prop) (by fun_prop) fun u => by positivity
    have h2 := (h1.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    simpa using h2
  have h1 := h _ _ _ (fun s hs => hs) hR hN 1 one_pos
  norm_num at h1

end

end LCC24.Altered

#print axioms LCC24.Altered.e₁_norm
#print axioms LCC24.Altered.scaled_norm
#print axioms LCC24.Altered.not_A4_wrong_power
#print axioms LCC24.Altered.not_A5_one
#print axioms LCC24.Altered.not_A5_at_zero
#print axioms LCC24.Altered.not_B1_wrong_sign
#print axioms LCC24.Altered.not_B1_closed_ball
#print axioms LCC24.Altered.not_B2_wrong_sign
#print axioms LCC24.Altered.not_B3_without_rule
#print axioms LCC24.Altered.not_B3_without_far
#print axioms LCC24.Altered.not_B4_least
#print axioms LCC24.Altered.not_C1_without_condition
#print axioms LCC24.Altered.open_end_rates
#print axioms LCC24.Altered.not_C1_bounded_only
#print axioms LCC24.Altered.not_C2_any_sign
