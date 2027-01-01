import LCC24_Largest
import LCC24_Number

/-!
# LCC24, sabotage of the additions (largest volume, finite time of the far clock). Altered statements, each proved FALSE

Nothing in this file is a target. Each theorem starts with "not".
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ContDiff NNReal Gradient InnerProductSpace

namespace LCC24.Altered

open LCC24

noncomputable section

/-- **The first-order gain with the wrong sign is false:** lifting the slice that hangs on p does not lower its volume. -/
theorem not_lift_lowers : ¬ ∀ (T : ℝ) (φ : Space → ℝ), ContDiff ℝ ∞ φ → HasCompactSupport φ → φ =ᶠ[𝓝 0] (fun _ => 1) →
    HasDerivAt (fun η : ℝ => ∫ x, excess (around (hang T)) (fun x => around (hang T) x + η * φ x) x)
      (-(4 * Real.pi * (T / A0 * |T / A0|))) 0 := fun h => by
  obtain ⟨φ, h1, h2, -, h4, -⟩ := lift_bump ({0} : Finset Space) 0
  have h5 := (h A0 φ h1 h2 h4).unique (lift_rate_hang h1 h2 h4)
  rw [div_self A0_pos.ne', abs_one] at h5
  linarith [Real.pi_pos]

/-- **"Every even slice has the largest volume with its far end given" is false.** -/
theorem not_every_even_slice_largest : ¬ ∀ (T : ℝ) (f : Space → ℝ), EvenSlice {p} f → Tendsto f (cocompact Space) (𝓝 T) → Largest f :=
  fun h => by
  have h1 : Largest (around (hang 1)) := h 1 _ (hang_evenSlice 1) (around_far (hang_far 1))
  have h2 := largest_is_flat (around_slice (hang_slice 1) (hang_centre 1)).lipschitz (around_far (hang_far 1)) h1
  have h3 := congrFun h2 0
  rw [around, norm_zero, hang_centre] at h3
  exact zero_ne_one h3

/-- **"There is one largest slice" without its far end given is false.** -/
theorem not_one_largest_without_far : ¬ ∃! f : Space → ℝ, LipschitzWith 1 f ∧ Largest f := fun ⟨_, _, h⟩ => by
  have h0 := h _ ⟨LipschitzWith.const' 0, flat_is_largest 0⟩
  have h1 := h _ ⟨LipschitzWith.const' 1, flat_is_largest 1⟩
  exact zero_ne_one (congrFun (h0.trans h1.symm) 0)

/-- **"The rate falls off as 1 - M/r whatever the lag does" is false.** -/
theorem not_rate_by_mass_alone : ¬ ∀ (M b : ℝ) (f : ℝ → ℝ → ℝ) (C : ℝ → ℝ), 0 ≤ M → 2 * M < b → Differentiable ℝ C →
    (∀ T, Outside M b T (f T) ∧ ∀ r, b < r → pullS (outα M) (outβ M) (f T) r = C T) →
    ∀ T, Tendsto (fun r => r * (1 - rateS (outα M) (outβ M) f T r)) atTop (𝓝 M) := fun h => by
  have hb : 2 * (1 : ℝ) < 3 := by norm_num
  have h1 := h 1 3 (fun T => outer 1 T T) id zero_le_one hb differentiable_id (fun T => outer_outside zero_le_one hb T T) 0
  have h2 := rate_falls_off zero_le_one hb (f := fun T => outer 1 T T) (C := id) (T₀ := 0) (C' := 1)
    (Eventually.of_forall fun T => outer_outside zero_le_one hb T T) (hasDerivAt_id 0)
  have h3 := tendsto_nhds_unique h1 h2
  norm_num at h3

/-- **The finite time without the named hypothesis on the mass is false:** if the lag may grow at any pace, slices stay under the first light ray
up to any far time. -/
theorem not_finite_without_mass {M b R : ℝ} (hM : 0 ≤ M) (hb : 2 * M < b) (hR : b < R) (t₀ T₀ c₀ : ℝ) :
    ¬ ∃ bound : ℝ, ∀ (f : ℝ → ℝ → ℝ) (C : ℝ → ℝ) (T₁ : ℝ), T₀ ≤ T₁ →
      (∀ T ∈ Icc T₀ T₁, Outside M b T (f T) ∧ ∀ r, b < r → pullS (outα M) (outβ M) (f T) r = C T) →
      ContinuousOn C (Icc T₀ T₁) → (∀ T ∈ Ioo T₀ T₁, DifferentiableAt ℝ C T) → C T₀ = c₀ → f T₁ R ≤ t₀ → T₁ ≤ bound := by
  rintro ⟨B, h⟩
  set T₁ := max B T₀ + 1 with hT1
  have h0 : T₀ < T₁ := by linarith [le_max_right B T₀]
  have hB : B < T₁ := by linarith [le_max_left B T₀]
  have hR0 : 0 < R := by linarith
  set L := |T₁ - t₀| with hL
  have hL0 : 0 ≤ L := abs_nonneg _
  set D := (R + 2 * L) ^ 2 with hD
  have hD0 : 0 < D := by positivity
  set C : ℝ → ℝ := fun T => c₀ + (D - c₀) / (T₁ - T₀) * (T - T₀) with hC
  have hCc : Differentiable ℝ C := by rw [hC]; fun_prop
  have hC0 : C T₀ = c₀ := by rw [hC]; simp
  have hC1 : C T₁ = D := by
    have : T₁ - T₀ ≠ 0 := by linarith
    rw [hC]; simp only; rw [div_mul_cancel₀ _ this]; ring
  refine absurd (h (fun T => outer M T (C T)) C T₁ h0.le (fun T _ => outer_outside hM hb T (C T)) hCc.continuous.continuousOn
    (fun T _ => hCc T) hC0 ?_) (not_le.mpr hB)
  have hint := slope_out_integrable hM hb hR.le D
  have h1 : ∀ s ∈ Ioi R, 0 ≤ slopeS (outα M) (outβ M) D s := fun s hs => by
    have hs' : R < s := hs
    rw [slope_out hM hb (hR.trans hs').le]
    have h2 : 0 < s - 2 * M := by linarith
    have h3 : 0 < s := by linarith
    positivity
  have h2 : L ≤ ∫ s in Ioi R, slopeS (outα M) (outβ M) D s := by
    calc L = ∫ _ in Ioc R (R + 2 * L), (1 / 2 : ℝ) := by
          rw [setIntegral_const, Real.volume_real_Ioc_of_le (by linarith), smul_eq_mul]; ring
      _ ≤ ∫ s in Ioc R (R + 2 * L), slopeS (outα M) (outβ M) D s := by
          refine setIntegral_mono_on (integrableOn_const measure_Ioc_lt_top.ne) (hint.mono_set Ioc_subset_Ioi_self) measurableSet_Ioc fun s hs => ?_
          have h3 : 0 < s - 2 * M := by linarith [hs.1]
          have h4 : 0 < s := by linarith [hs.1]
          have hq := quart_pos hM hb (hR.trans hs.1).le D
          have h5 : √(quart M D s) ≤ 2 * D := by
            rw [Real.sqrt_le_left (by positivity), quart]
            have h6 : s ^ 2 ≤ D := pow_le_pow_left₀ h4.le hs.2 2
            have h7 : s ^ 3 * (s - 2 * M) ≤ s ^ 4 := by
              have : 0 ≤ s ^ 3 * (2 * M) := by positivity
              nlinarith
            have h8 : s ^ 4 ≤ D ^ 2 := by nlinarith [sq_nonneg s]
            nlinarith
          rw [slope_out hM hb (hR.trans hs.1).le, le_div_iff₀ (mul_pos h3 (Real.sqrt_pos.mpr hq))]
          have h6 := mul_le_mul_of_nonneg_left h5 h3.le
          have h7 : 0 ≤ D * (2 * M) := by positivity
          nlinarith
      _ ≤ _ := setIntegral_mono_set hint ((ae_restrict_mem measurableSet_Ioi).mono h1) (LE.le.eventuallyLE Ioc_subset_Ioi_self)
  change outer M T₁ (C T₁) R ≤ t₀
  rw [hC1, outer]
  linarith [le_abs_self (T₁ - t₀)]

end

end LCC24.Altered

#print axioms LCC24.Altered.not_lift_lowers
#print axioms LCC24.Altered.not_every_even_slice_largest
#print axioms LCC24.Altered.not_one_largest_without_far
#print axioms LCC24.Altered.not_rate_by_mass_alone
#print axioms LCC24.Altered.not_finite_without_mass
