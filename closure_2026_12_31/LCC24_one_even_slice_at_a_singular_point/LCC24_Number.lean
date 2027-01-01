import LCC24_Meeting

/-!
# LCC24, beyond the brief: the number A0 between two bounds

A0 = Int_0^oo ds / sqrt(1 + s^4). On [0, 1] the function 1/sqrt(1 + x) lies between two cubics, and the part of the integral beyond s = 1 is
the same as the part before it (s -> 1/s). So 1.85 < A0 < 1.856, hence 0.29 < 1/A0^2 < 0.293: in flat space a slice with the time T far
away that stays under the first light ray from p has a pull above 0.29 T^2.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology

namespace LCC24

noncomputable section

/-- a cubic in x -/
def cub (a b c d x : ℝ) : ℝ := a + b * x + c * x ^ 2 + d * x ^ 3

/-- its integral along s with x = s^4 -/
def cubI (a b c d s : ℝ) : ℝ := a * s + b / 5 * s ^ 5 + c / 9 * s ^ 9 + d / 13 * s ^ 13

theorem cubI_deriv (a b c d s : ℝ) : HasDerivAt (cubI a b c d) (cub a b c d (s ^ 4)) s := by
  have h1 := ((((hasDerivAt_id s).const_mul a).fun_add ((hasDerivAt_pow 5 s).const_mul (b / 5))).fun_add
    ((hasDerivAt_pow 9 s).const_mul (c / 9))).fun_add ((hasDerivAt_pow 13 s).const_mul (d / 13))
  refine h1.congr_deriv ?_
  rw [cub]; push_cast; ring

theorem cub_near (a b c d : ℝ) : IntegrableOn (fun s => cub a b c d (s ^ 4)) (Ioc 0 1) ∧
    ∫ s in Ioc (0 : ℝ) 1, cub a b c d (s ^ 4) = cubI a b c d 1 := by
  have h0 : Continuous fun s : ℝ => cub a b c d (s ^ 4) := by unfold cub; fun_prop
  have h1 := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := 1) (fun s _ => cubI_deriv a b c d s)
    (h0.intervalIntegrable 0 1)
  rw [intervalIntegral.integral_of_le zero_le_one] at h1
  exact ⟨h0.integrableOn_Ioc, by rw [h1]; simp [cubI]⟩

theorem cub_far {a b c d : ℝ} (hp : ∀ x ∈ Icc (0 : ℝ) 1, 0 ≤ cub a b c d x) :
    IntegrableOn (fun s : ℝ => cub a b c d (s⁻¹ ^ 4) * (1 / s ^ 2)) (Ioi 1) ∧
      ∫ s in Ioi (1 : ℝ), cub a b c d (s⁻¹ ^ 4) * (1 / s ^ 2) = cubI a b c d 1 := by
  have h1 : ∀ s ∈ Ici (1 : ℝ), HasDerivAt (fun s : ℝ => -cubI a b c d s⁻¹) (cub a b c d (s⁻¹ ^ 4) * (1 / s ^ 2)) s := fun s hs => by
    have hs0 : s ≠ 0 := (lt_of_lt_of_le one_pos hs).ne'
    refine ((cubI_deriv a b c d s⁻¹).comp s (hasDerivAt_inv hs0)).fun_neg.congr_deriv ?_
    rw [one_div]; ring
  have h2 : Tendsto (fun s : ℝ => -cubI a b c d s⁻¹) atTop (𝓝 0) := by
    have h3 : Continuous (cubI a b c d) := by unfold cubI; fun_prop
    have h4 := ((h3.tendsto 0).comp tendsto_inv_atTop_zero).neg
    simpa [cubI, Function.comp_def] using h4
  have h3 : ∀ s ∈ Ioi (1 : ℝ), 0 ≤ cub a b c d (s⁻¹ ^ 4) * (1 / s ^ 2) := fun s hs => by
    have hs1 : (1 : ℝ) < s := hs
    have h4 : s⁻¹ ≤ 1 := inv_le_one_of_one_le₀ hs1.le
    exact mul_nonneg (hp _ ⟨by positivity, pow_le_one₀ (by positivity) h4⟩) (by positivity)
  have h4 := integrableOn_Ioi_deriv_of_nonneg' h1 h3 h2
  refine ⟨h4, ?_⟩
  rw [integral_Ioi_of_hasDerivAt_of_tendsto' h1 h4 h2]; simp

/-- beyond s = 1 the function is that before it, seen from 1/s -/
theorem unit_slope_far {s : ℝ} (hs : 1 < s) : 1 / √(1 + s ^ 4) = 1 / √(1 + s⁻¹ ^ 4) * (1 / s ^ 2) := by
  have hs0 : 0 < s := by linarith
  have h1 : 1 + s ^ 4 = (s ^ 2) ^ 2 * (1 + s⁻¹ ^ 4) := by field_simp; ring
  rw [h1, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
  have : 0 < √(1 + s⁻¹ ^ 4) := Real.sqrt_pos.mpr (by positivity)
  field_simp

theorem A0_split : A0 = (∫ s in Ioc (0 : ℝ) 1, 1 / √(1 + s ^ 4)) + ∫ s in Ioi (1 : ℝ), 1 / √(1 + s ^ 4) := by
  rw [A0, ← setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi (unit_slope_integrable.mono_set Ioc_subset_Ioi_self)
    (unit_slope_integrable.mono_set (Ioi_subset_Ioi zero_le_one)), Ioc_union_Ioi_eq_Ioi zero_le_one]

theorem A0_le {a b c d : ℝ} (h0 : ∀ x ∈ Icc (0 : ℝ) 1, 0 ≤ cub a b c d x)
    (h1 : ∀ x ∈ Icc (0 : ℝ) 1, 1 / √(1 + x) ≤ cub a b c d x) : A0 ≤ 2 * cubI a b c d 1 := by
  have h2 : ∫ s in Ioc (0 : ℝ) 1, 1 / √(1 + s ^ 4) ≤ cubI a b c d 1 := by
    rw [← (cub_near a b c d).2]
    exact setIntegral_mono_on (unit_slope_integrable.mono_set Ioc_subset_Ioi_self) (cub_near a b c d).1 measurableSet_Ioc
      fun s hs => h1 _ ⟨by positivity, pow_le_one₀ hs.1.le hs.2⟩
  have h3 : ∫ s in Ioi (1 : ℝ), 1 / √(1 + s ^ 4) ≤ cubI a b c d 1 := by
    rw [← (cub_far h0).2]
    refine setIntegral_mono_on (unit_slope_integrable.mono_set (Ioi_subset_Ioi zero_le_one)) (cub_far h0).1 measurableSet_Ioi
      fun s hs => ?_
    have hs1 : (1 : ℝ) < s := hs
    rw [unit_slope_far hs1]
    exact mul_le_mul_of_nonneg_right (h1 _ ⟨by positivity, pow_le_one₀ (by positivity) (inv_le_one_of_one_le₀ hs1.le)⟩) (by positivity)
  rw [A0_split]; linarith

theorem A0_ge {a b c d : ℝ} (h0 : ∀ x ∈ Icc (0 : ℝ) 1, 0 ≤ cub a b c d x)
    (h1 : ∀ x ∈ Icc (0 : ℝ) 1, cub a b c d x ≤ 1 / √(1 + x)) : 2 * cubI a b c d 1 ≤ A0 := by
  have h2 : cubI a b c d 1 ≤ ∫ s in Ioc (0 : ℝ) 1, 1 / √(1 + s ^ 4) := by
    rw [← (cub_near a b c d).2]
    exact setIntegral_mono_on (cub_near a b c d).1 (unit_slope_integrable.mono_set Ioc_subset_Ioi_self) measurableSet_Ioc
      fun s hs => h1 _ ⟨by positivity, pow_le_one₀ hs.1.le hs.2⟩
  have h3 : cubI a b c d 1 ≤ ∫ s in Ioi (1 : ℝ), 1 / √(1 + s ^ 4) := by
    rw [← (cub_far h0).2]
    refine setIntegral_mono_on (cub_far h0).1 (unit_slope_integrable.mono_set (Ioi_subset_Ioi zero_le_one)) measurableSet_Ioi
      fun s hs => ?_
    have hs1 : (1 : ℝ) < s := hs
    rw [unit_slope_far hs1]
    exact mul_le_mul_of_nonneg_right (h1 _ ⟨by positivity, pow_le_one₀ (by positivity) (inv_le_one_of_one_le₀ hs1.le)⟩) (by positivity)
  rw [A0_split]; linarith

/-- **The number.** 1.85 < A0 < 1.856 -/
theorem A0_between : 1.85 < A0 ∧ A0 < 1.856 := by
  have hpos : ∀ x ∈ Icc (0 : ℝ) 1, 0 ≤ cub (2001 / 2000) (-61 / 125) (29 / 100) (-19 / 200) x := fun x hx => by
    have h3 : x ^ 3 ≤ 1 := pow_le_one₀ hx.1 hx.2
    rw [cub]; nlinarith [hx.1, hx.2, sq_nonneg x]
  have hpos' : ∀ x ∈ Icc (0 : ℝ) 1, 0 ≤ cub (999 / 1000) (-247 / 500) (307 / 1000) (-109 / 1000) x := fun x hx => by
    have h3 : x ^ 3 ≤ 1 := pow_le_one₀ hx.1 hx.2
    rw [cub]; nlinarith [hx.1, hx.2, sq_nonneg x]
  have hup : A0 ≤ 2 * cubI (2001 / 2000) (-61 / 125) (29 / 100) (-19 / 200) 1 := by
    refine A0_le hpos fun x hx => ?_
    have hx0 := hx.1
    have hx1 : 0 ≤ 1 - x := by linarith [hx.2]
    have hy : 0 < √(1 + x) := Real.sqrt_pos.mpr (by linarith)
    have h1 : 0 ≤ cub (2001 / 2000) (-61 / 125) (29 / 100) (-19 / 200) x ^ 2 * (1 + x) - 1 := by
      have e : cub (2001 / 2000) (-61 / 125) (29 / 100) (-19 / 200) x ^ 2 * (1 + x) - 1
          = 4001/4000000 * x ^ 0 * (1 - x) ^ 11 + 7103/200000 * x ^ 1 * (1 - x) ^ 10 + 568329/4000000 * x ^ 2 * (1 - x) ^ 9
          + 381811/2000000 * x ^ 3 * (1 - x) ^ 8 + 95371/2000000 * x ^ 4 * (1 - x) ^ 7 + 49039/1000000 * x ^ 5 * (1 - x) ^ 6
          + 209109/400000 * x ^ 6 * (1 - x) ^ 5 + 483603/500000 * x ^ 7 * (1 - x) ^ 4 + 3221777/4000000 * x ^ 8 * (1 - x) ^ 3
          + 166539/500000 * x ^ 9 * (1 - x) ^ 2 + 46297/800000 * x ^ 10 * (1 - x) ^ 1 + 89/80000 * x ^ 11 * (1 - x) ^ 0 := by
        rw [cub]; ring
      rw [e]; positivity
    rw [div_le_iff₀ hy]
    have h2 := Real.sq_sqrt (by linarith : 0 ≤ 1 + x)
    have h3 := mul_nonneg (hpos x hx) hy.le
    nlinarith
  have hlo : 2 * cubI (999 / 1000) (-247 / 500) (307 / 1000) (-109 / 1000) 1 ≤ A0 := by
    refine A0_ge hpos' fun x hx => ?_
    have hx0 := hx.1
    have hx1 : 0 ≤ 1 - x := by linarith [hx.2]
    have hy : 0 < √(1 + x) := Real.sqrt_pos.mpr (by linarith)
    have h1 : 0 ≤ 1 - cub (999 / 1000) (-247 / 500) (307 / 1000) (-109 / 1000) x ^ 2 * (1 + x) := by
      have e : 1 - cub (999 / 1000) (-247 / 500) (307 / 1000) (-109 / 1000) x ^ 2 * (1 + x)
          = 1999/1000000 * x ^ 0 * (1 - x) ^ 11 + 11/1000 * x ^ 1 * (1 - x) ^ 10 + 25929/200000 * x ^ 2 * (1 - x) ^ 9
          + 166329/250000 * x ^ 3 * (1 - x) ^ 8 + 326959/200000 * x ^ 4 * (1 - x) ^ 7 + 109171/50000 * x ^ 5 * (1 - x) ^ 6
          + 797879/500000 * x ^ 6 * (1 - x) ^ 5 + 273127/500000 * x ^ 7 * (1 - x) ^ 4 + 8923/250000 * x ^ 8 * (1 - x) ^ 3
          + 4961/250000 * x ^ 9 * (1 - x) ^ 2 + 39527/1000000 * x ^ 10 * (1 - x) ^ 1 + 5791/500000 * x ^ 11 * (1 - x) ^ 0 := by
        rw [cub]; ring
      rw [e]; positivity
    rw [le_div_iff₀ hy]
    have h2 := Real.sq_sqrt (by linarith : 0 ≤ 1 + x)
    have h3 := mul_nonneg (hpos' x hx) hy.le
    nlinarith
  constructor
  · refine lt_of_lt_of_le ?_ hlo
    rw [cubI]; norm_num
  · refine lt_of_le_of_lt hup ?_
    rw [cubI]; norm_num

/-- 0.29 < 1/A0^2 < 0.293 -/
theorem pull_number : 0.29 < 1 / A0 ^ 2 ∧ 1 / A0 ^ 2 < 0.293 := by
  have h1 := A0_between
  have h2 : 0 < A0 ^ 2 := pow_pos A0_pos 2
  constructor
  · rw [lt_div_iff₀ h2]; nlinarith [h1.1, h1.2]
  · rw [div_lt_iff₀ h2]; nlinarith [h1.1, h1.2]

/-- flat space: under the first light ray from p the pull is above 0.29 T^2 -/
theorem flat_under_light_number {f : ℝ → ℝ} (h : RoundEven f) {C T : ℝ} (hC : ∀ r, 0 < r → pull f r = C)
    (hT : Tendsto f atTop (𝓝 T)) (hT0 : 0 < T) (under : ∀ r, 0 < r → f r ≤ r) : 0.29 * T ^ 2 < C := by
  have h1 := flat_under_light h hC hT hT0.le under
  have h2 : (T / A0) ^ 2 = 1 / A0 ^ 2 * T ^ 2 := by ring
  rw [h2] at h1
  exact lt_of_lt_of_le (mul_lt_mul_of_pos_right pull_number.1 (by positivity)) h1

/-- the time 3M A0^2 of the meeting, in units of M: below 10.34 -/
theorem meeting_number : 3 * A0 ^ 2 < 10.34 := by
  have h1 := A0_between
  nlinarith [h1.1, h1.2]

end

end LCC24

#print axioms LCC24.cubI_deriv
#print axioms LCC24.cub_near
#print axioms LCC24.cub_far
#print axioms LCC24.unit_slope_far
#print axioms LCC24.A0_split
#print axioms LCC24.A0_le
#print axioms LCC24.A0_ge
#print axioms LCC24.A0_between
#print axioms LCC24.pull_number
#print axioms LCC24.flat_under_light_number
#print axioms LCC24.meeting_number
