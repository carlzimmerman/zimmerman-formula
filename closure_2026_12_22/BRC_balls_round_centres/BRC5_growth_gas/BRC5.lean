import Mathlib

/-!
# BRC5: small ripples on an even medium under "balls round the centre"
Lean certifies that conclusions follow from premises, not the premises. One peak, one radius: the ball holds `ε μ` more than the mean, the three slopes of the
blurred density are `ε h₁, ε h₂, ε h₃` (`h` is their product), `B` is what the determinant is divided by, `q` the power in the centre factor, `H` the law's pull on a mass `m`.
-/
namespace BRC5
open MeasureTheory Filter Topology Asymptotics intervalIntegral

/-- Energy of one ball: `Int_0^M [H m - c m]_+ dm`. -/
noncomputable def V (H : ℝ → ℝ) (c M : ℝ) : ℝ := ∫ m in (0:ℝ)..M, max (H m - c * m) 0

/-- The centre factor for slopes of size `ε`. -/
noncomputable def D (q h B ε : ℝ) : ℝ := (ε ^ 3 * h / B) ^ q

/-- **The ball:** if the law's pull is at most `K sqrt m`, its energy is at most `(2/3) K M^(3/2)`. -/
theorem ball_bound (H : ℝ → ℝ) (c K M : ℝ) (hc : 0 ≤ c) (hK : 0 ≤ K) (hM : 0 ≤ M) (hH : Continuous H)
    (hb : ∀ m, 0 ≤ m → H m ≤ K * m ^ (1 / 2 : ℝ)) : V H c M ≤ 2 / 3 * K * M ^ (3 / 2 : ℝ) := by
  have h1 : V H c M ≤ ∫ m in (0:ℝ)..M, K * m ^ (1 / 2 : ℝ) := by
    apply intervalIntegral.integral_mono_on hM
    · exact ((hH.sub (continuous_const.mul continuous_id)).max continuous_const).intervalIntegrable _ _
    · exact (intervalIntegrable_rpow' (by norm_num)).const_mul K
    · intro m hm
      apply max_le
      · have := hb m hm.1; nlinarith [mul_nonneg hc hm.1]
      · exact mul_nonneg hK (Real.rpow_nonneg hm.1 _)
  refine h1.trans (le_of_eq ?_)
  rw [intervalIntegral.integral_const_mul, integral_rpow (Or.inl (by norm_num))]
  norm_num
  ring

theorem V_nonneg (H : ℝ → ℝ) (c M : ℝ) (hM : 0 ≤ M) : 0 ≤ V H c M :=
  intervalIntegral.integral_nonneg hM fun _ _ => le_max_right _ _

/-- **One peak, one radius: the extra energy is at most a constant times `ε^(3 q + 3/2)`.** -/
theorem peak_bound (H : ℝ → ℝ) (c K μ h B q ε : ℝ) (hc : 0 ≤ c) (hK : 0 ≤ K) (hμ : 0 ≤ μ) (hh : 0 ≤ h) (hB : 0 < B) (hε : 0 < ε)
    (hH : Continuous H) (hb : ∀ m, 0 ≤ m → H m ≤ K * m ^ (1 / 2 : ℝ)) :
    D q h B ε * V H c (ε * μ) ≤ (h / B) ^ q * (2 / 3 * K * μ ^ (3 / 2 : ℝ)) * ε ^ (3 * q + 3 / 2) := by
  have hD : D q h B ε = ε ^ (3 * q) * (h / B) ^ q := by
    unfold D
    rw [mul_div_assoc, Real.mul_rpow (by positivity) (by positivity), Real.rpow_mul hε.le]
    norm_num
  have hV := ball_bound H c K (ε * μ) hc hK (by positivity) hH hb
  rw [Real.mul_rpow hε.le hμ] at hV
  rw [hD, Real.rpow_add hε]
  calc ε ^ (3 * q) * (h / B) ^ q * V H c (ε * μ)
      ≤ ε ^ (3 * q) * (h / B) ^ q * (2 / 3 * K * (ε ^ (3 / 2 : ℝ) * μ ^ (3 / 2 : ℝ))) := mul_le_mul_of_nonneg_left hV (by positivity)
    _ = _ := by ring

/-- **The root is what is needed, and any power above 1/6 would do.** -/
theorem power_needed (q : ℝ) : 2 < 3 * q + 3 / 2 ↔ 1 / 6 < q := by constructor <;> intro h <;> linarith

/-- With the frozen power 1/2 the order is exactly 3. -/
theorem frozen_power : 3 * (1 / 2 : ℝ) + 3 / 2 = 3 := by norm_num

/-- **All peaks and radii together, power 1/2:** a sum of finitely many such terms bounded by `C i ε^3` is bounded by `(Σ C i) ε^3`. -/
theorem total_bound {ι : Type*} (s : Finset ι) (W : ι → ℝ → ℝ) (C : ι → ℝ) (ε : ℝ) (h : ∀ i ∈ s, |W i ε| ≤ C i * |ε| ^ 3) :
    |∑ i ∈ s, W i ε| ≤ (∑ i ∈ s, C i) * |ε| ^ 3 := by
  rw [Finset.sum_mul]; exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum h)

/-- **So nothing is left at second order in the energy**, that is at first order in the pull. -/
theorem silent_at_second_order (U : ℝ → ℝ) (C δ : ℝ) (hδ : 0 < δ) (h : ∀ ε, |ε| ≤ δ → |U ε| ≤ C * |ε| ^ 3) :
    U =o[𝓝 0] fun ε => ε ^ 2 := by
  have h1 : U =O[𝓝 0] fun ε : ℝ => ε ^ 3 := by
    apply IsBigO.of_bound C
    filter_upwards [Metric.closedBall_mem_nhds (0 : ℝ) hδ] with ε hx
    have : |ε| ≤ δ := by simpa [Real.dist_eq] using hx
    simpa [Real.norm_eq_abs, abs_pow] using h ε this
  exact h1.trans_isLittleO (isLittleO_pow_pow (by norm_num))

/-- **Without the centre factor it would fail:** the deep ball alone costs `(2/3) ε^(3/2)`, which is not small against `ε^2`: a ripple of any size would be pulled at once. -/
theorem no_factor_not_silent : ¬ ((fun ε : ℝ => 2 / 3 * ε ^ (3 / 2 : ℝ)) =o[𝓝[>] 0] fun ε => ε ^ 2) := by
  intro h
  have h1 := h.def (c := 1 / 2) (by norm_num)
  have h2 : ∀ᶠ ε : ℝ in 𝓝[>] 0, ε < 1 := (eventually_lt_nhds one_pos).filter_mono nhdsWithin_le_nhds
  obtain ⟨x, ⟨hx, hx1⟩, hp⟩ := ((h1.and h2).and self_mem_nhdsWithin).exists
  have hp' : (0 : ℝ) < x := hp
  rw [Real.norm_of_nonneg (by positivity), Real.norm_of_nonneg (by positivity)] at hx
  have h3 : x ^ 2 ≤ x ^ (3 / 2 : ℝ) := by
    rw [← Real.rpow_natCast x 2]
    exact Real.rpow_le_rpow_of_exponent_ge hp' hx1.le (by norm_num)
  have : 0 < x ^ 2 := by positivity
  linarith

/-- **A peak that dies at radius `R`** makes the slope of the centre factor grow like `(R - r)^(-3/4)`. That can be integrated over the radius: the pull stays finite. -/
theorem dying_peak_integrable (R : ℝ) : IntervalIntegrable (fun r : ℝ => (R - r) ^ (-(3 / 4) : ℝ)) volume 0 R := by
  have h : IntervalIntegrable (fun x : ℝ => x ^ (-(3 / 4) : ℝ)) volume 0 R := intervalIntegrable_rpow' (by norm_num)
  simpa using (h.comp_sub_left R).symm
end BRC5
#print axioms BRC5.ball_bound
#print axioms BRC5.peak_bound
#print axioms BRC5.power_needed
#print axioms BRC5.total_bound
#print axioms BRC5.silent_at_second_order
#print axioms BRC5.no_factor_not_silent
#print axioms BRC5.dying_peak_integrable
