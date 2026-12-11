import Mathlib
-- BHS1 A3 MUTATE twin: each statement is false; the file must fail (exit 1).
namespace BHS1M3
-- blend slope 1 at 0
theorem m1 (A6 : ℝ) : HasDerivAt (fun x : ℝ => A6 * x ^ 6) 1 0 := by
  have h := (hasDerivAt_pow 6 (0:ℝ)).const_mul A6
  simpa using h
-- wrong sign of the Lambda shift
theorem m2 (Lam K γ F0 : ℝ) (hK : K ≠ 0) : -Lam / (2 * K) - γ * F0 = -(Lam - 2 * K * γ * F0) / (2 * K) := by
  field_simp
  ring
-- held side with Y <= 0 pushes F' up
theorem m3 (Y gN : ℝ) (hY : Y ≤ 0) (hY1 : |Y| < 1) (hg : 0 < gN) : 0 < Y * |Y| / (1 - |Y|) - gN := by
  have h1 : 0 < 1 - |Y| := by linarith
  have h2 : Y * |Y| ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hY (abs_nonneg Y)
  have h3 : Y * |Y| / (1 - |Y|) ≤ 0 := div_nonpos_of_nonpos_of_nonneg h2 h1.le
  linarith
-- wrong-sign stiffness: a function starting at 0 with negative slope ends positive
theorem m4 (f f' : ℝ → ℝ) (R δ : ℝ) (hδ : 0 < δ)
    (hc : ContinuousOn f (Set.Icc R (R + δ)))
    (hd : ∀ x ∈ Set.Ioo R (R + δ), HasDerivAt f (f' x) x)
    (hneg : ∀ x ∈ Set.Ioo R (R + δ), f' x < 0) (h0 : f R = 0) : 0 < f (R + δ) := by
  have hanti : StrictAntiOn f (Set.Icc R (R + δ)) := by
    apply strictAntiOn_of_deriv_neg (convex_Icc R (R + δ)) hc
    intro x hx
    rw [interior_Icc] at hx
    rw [(hd x hx).deriv]
    exact hneg x hx
  have := hanti (Set.left_mem_Icc.mpr (by linarith)) (Set.right_mem_Icc.mpr (by linarith)) (by linarith)
  linarith
-- shell cost bounded by 1
theorem m5 (c ε : ℝ) (hc : c ≠ 0) (hε : 0 < ε) : c ^ 2 / (2 * ε) ≤ 1 := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [sq_nonneg c]
end BHS1M3
