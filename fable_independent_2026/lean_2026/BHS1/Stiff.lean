import Mathlib

/-!
# BHS1.Stiff — addendum A3: the stiffness term gamma_L F(Pi) on the stealth hole and at a junction

SKY1's term: -gamma_L F(Pi), Pi = D.P, gamma_L = K L*^2/2; F raw = max(Pi,0)^2/2, adopted blend = A6 q^6 near 0.
* `blend_deriv_zero`, `raw_deriv_zero`: F'(0) = 0 for both forms (with F(0) = 0): on P = 0 (so Pi = 0) every EL
  contribution of the term vanishes (`bhs1_a3.out`: the only residual with generic F is -gamma_L F(0) r^2).
* `lambda_shift`: that residual is a shift Lambda -> Lambda + 2 K gamma_L F(0).
* `linear_rescale`: a linear F = f1 Pi only rescales P.A (plus a divergence).
* `held_rhs_neg`: on the held side with Y <= 0, W'(Y) - Y - g_N < 0.
* `interface_step`: a function that is 0 at R and has negative derivative just beyond R is negative there; with
  F' >= 0 this is the contradiction that keeps A1's NO with gamma_L > 0.
* `shell_cost`: an upward P jump smoothed over eps costs at least c^2/(2 eps) of F action: unbounded.
-/

namespace BHS1

theorem blend_deriv_zero (A6 : ℝ) : HasDerivAt (fun x : ℝ => A6 * x ^ 6) 0 0 := by
  have h := (hasDerivAt_pow 6 (0:ℝ)).const_mul A6
  simpa using h

theorem raw_bound (x : ℝ) : |max x 0 ^ 2 / 2| ≤ x ^ 2 / 2 := by
  rcases le_total x 0 with h | h
  · rw [max_eq_right h]; simp; positivity
  · rw [max_eq_left h, abs_of_nonneg (by positivity)]

theorem raw_deriv_zero : HasDerivAt (fun x : ℝ => max x 0 ^ 2 / 2) 0 0 := by
  rw [hasDerivAt_iff_isLittleO]
  have hO : (fun x : ℝ => max x 0 ^ 2 / 2) =O[nhds 0] (fun x : ℝ => x ^ 2) := by
    refine Asymptotics.IsBigO.of_bound 1 (Filter.Eventually.of_forall fun x => ?_)
    have := raw_bound x
    simp only [Real.norm_eq_abs, one_mul]
    calc |max x 0 ^ 2 / 2| ≤ x ^ 2 / 2 := this
      _ ≤ |x ^ 2| := by rw [abs_of_nonneg (by positivity)]; nlinarith [sq_nonneg x]
  have ho : (fun x : ℝ => x ^ 2) =o[nhds 0] (fun x : ℝ => x) := by
    have := Asymptotics.isLittleO_pow_id (𝕜 := ℝ) (n := 2) (by norm_num)
    simpa using this
  have := hO.trans_isLittleO ho
  simpa using this

theorem lambda_shift (Lam K γ F0 : ℝ) (hK : K ≠ 0) :
    -Lam / (2 * K) - γ * F0 = -(Lam + 2 * K * γ * F0) / (2 * K) := by
  field_simp
  ring

theorem linear_rescale (PA divP γ f1 : ℝ) :
    PA - γ * (f1 * (divP - PA)) = (1 + γ * f1) * PA - γ * f1 * divP := by ring

theorem held_rhs_neg (Y gN : ℝ) (hY : Y ≤ 0) (hY1 : |Y| < 1) (hg : 0 < gN) :
    Y * |Y| / (1 - |Y|) - gN < 0 := by
  have h1 : 0 < 1 - |Y| := by linarith
  have h2 : Y * |Y| ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hY (abs_nonneg Y)
  have h3 : Y * |Y| / (1 - |Y|) ≤ 0 := div_nonpos_of_nonpos_of_nonneg h2 h1.le
  linarith

theorem interface_step (f f' : ℝ → ℝ) (R δ : ℝ) (hδ : 0 < δ)
    (hc : ContinuousOn f (Set.Icc R (R + δ)))
    (hd : ∀ x ∈ Set.Ioo R (R + δ), HasDerivAt f (f' x) x)
    (hneg : ∀ x ∈ Set.Ioo R (R + δ), f' x < 0) (h0 : f R = 0) : f (R + δ) < 0 := by
  have hanti : StrictAntiOn f (Set.Icc R (R + δ)) := by
    apply strictAntiOn_of_deriv_neg (convex_Icc R (R + δ)) hc
    intro x hx
    rw [interior_Icc] at hx
    rw [(hd x hx).deriv]
    exact hneg x hx
  have := hanti (Set.left_mem_Icc.mpr (by linarith)) (Set.right_mem_Icc.mpr (by linarith)) (by linarith)
  linarith

theorem shell_cost (c M ε : ℝ) (hc : c ≠ 0) (hM : 0 < M) (hε : 0 < ε) (hεM : ε ≤ c ^ 2 / (2 * M)) :
    M ≤ c ^ 2 / (2 * ε) := by
  have hc2 : 0 < c ^ 2 := by positivity
  rw [le_div_iff₀ (by positivity)]
  rw [le_div_iff₀ (by positivity)] at hεM
  nlinarith

end BHS1
