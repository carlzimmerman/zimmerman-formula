import Mathlib

/-! HFL2: why the window law (closure_2026_12_22/BLW_window_law) stretches a halo along its galaxy at first order in size over distance.
Units: G M = 1, a0 = 1. In the weak limit a ball of radius R holding a share F of the galaxy counts with weight (3/(4 pi)) sqrt F / R^4.
F(s) is the share of the galaxy beyond a plane at height s; J = Int ds (sqrt F(s) + sqrt(1 - F(s)) - 1) over the galaxy's extent.
Information only: adopts nothing; kappa = 1/2, 5.41 and L* are fitted. -/

namespace HFL2
open Real MeasureTheory Set

/-- L1: the square roots of two shares add up to at least one -/
theorem L1_ge (F : ℝ) (h0 : 0 ≤ F) (h1 : F ≤ 1) : 1 ≤ √F + √(1 - F) := by
  have a := Real.sqrt_nonneg F
  have b := Real.sqrt_nonneg (1 - F)
  have c := Real.sq_sqrt h0
  have d := Real.sq_sqrt (by linarith : (0:ℝ) ≤ 1 - F)
  nlinarith [mul_nonneg a b]

/-- L1: and to exactly one only when the edge misses the galaxy -/
theorem L1_eq (F : ℝ) (h0 : 0 ≤ F) (h1 : F ≤ 1) : √F + √(1 - F) = 1 ↔ F = 0 ∨ F = 1 := by
  constructor
  · intro h
    have c := Real.sq_sqrt h0
    have d := Real.sq_sqrt (by linarith : (0:ℝ) ≤ 1 - F)
    have e : √F * √(1 - F) = 0 := by nlinarith
    rcases mul_eq_zero.mp e with e | e
    · left; exact (Real.sqrt_eq_zero h0).mp e
    · right; have := (Real.sqrt_eq_zero (by linarith : (0:ℝ) ≤ 1 - F)).mp e; linarith
  · rintro (h | h) <;> simp [h]

/-- strictly more than one when the edge cuts the galaxy -/
theorem L1_gt (F : ℝ) (h0 : 0 < F) (h1 : F < 1) : 1 < √F + √(1 - F) := by
  refine lt_of_le_of_ne (L1_ge F h0.le h1.le) (fun h => ?_)
  rcases (L1_eq F h0.le h1.le).mp h.symm with h | h <;> linarith

/-- L1: J is positive in every direction in which the galaxy has any extent [a, b] -/
theorem L1_J_pos (F : ℝ → ℝ) (a b : ℝ) (hab : a < b) (hF : Continuous F) (h : ∀ s ∈ Ioo a b, 0 < F s ∧ F s < 1) :
    0 < ∫ s in a..b, (√(F s) + √(1 - F s) - 1) := by
  refine intervalIntegral.intervalIntegral_pos_of_pos_on ?_ (fun s hs => ?_) hab
  · exact (((Real.continuous_sqrt.comp hF).add (Real.continuous_sqrt.comp (continuous_const.sub hF))).sub continuous_const).intervalIntegrable _ _
  · have := L1_gt (F s) (h s hs).1 (h s hs).2; linarith

/-- L1: under Newton the same sum is zero in every direction: no first-order stretch -/
theorem L1_newton (F : ℝ → ℝ) (a b : ℝ) : ∫ s in a..b, (F s + (1 - F s) - 1) = 0 := by simp

/-- L2: balls through the galaxy that also hold a point at distance x, at angle with cosine c, have R > x/(2c); their weight R^2/R^4 sums to 2c/x -/
theorem L2_balls (x c : ℝ) (hx : 0 < x) (hc : 0 < c) : ∫ R in Ioi (x / (2 * c)), R ^ (-2 : ℝ) = 2 * c / x := by
  have h := integral_Ioi_rpow_of_lt (by norm_num : (-2 : ℝ) < -1) (by positivity : 0 < x / (2 * c))
  rw [h]
  have e : (-2 : ℝ) + 1 = -1 := by norm_num
  rw [e, Real.rpow_neg_one]
  field_simp

/-- the ball of radius R centred on the line at distance R holds the point when x^2 < 2 R x c -/
theorem L2_holds (x R c : ℝ) (hx : 0 < x) (hc : 0 < c) : x ^ 2 + R ^ 2 - 2 * x * R * c < R ^ 2 ↔ x / (2 * c) < R := by
  rw [div_lt_iff₀ (by positivity)]
  constructor <;> intro h <;> nlinarith

/-- L2: the angle sum for the l = 2 part, Int_0^1 c P2(c) dc = 1/8 -/
theorem L2_angle : ∫ c in (0:ℝ)..1, c * ((3 * c ^ 2 - 1) / 2) = 1 / 8 := by
  have h : ∀ c : ℝ, c * ((3 * c ^ 2 - 1) / 2) = (3 / 2) * c ^ 3 - (1 / 2) * c := fun c => by ring
  simp_rw [h]
  rw [intervalIntegral.integral_sub ((by fun_prop : Continuous fun c : ℝ => (3 / 2) * c ^ 3).intervalIntegrable _ _) ((by fun_prop : Continuous fun c : ℝ => (1 / 2) * c).intervalIntegrable _ _)]
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, integral_pow, integral_id]
  norm_num

/-- the same for the round part, Int_0^1 c dc = 1/2 -/
theorem L2_round : ∫ c in (0:ℝ)..1, c = 1 / 2 := by rw [integral_id]; norm_num

/-- radial part of the Laplacian of f(r) P_l, from f' = f1 and f'' = f2 -/
noncomputable def lap (f f1 f2 : ℝ → ℝ) (l r : ℝ) : ℝ := f2 r + 2 * f1 r / r - l * (l + 1) * f r / r ^ 2

theorem d_inv (r : ℝ) (hr : r ≠ 0) : HasDerivAt (fun r : ℝ => 1 / r) (-1 / r ^ 2) r := by
  have := hasDerivAt_inv hr
  simpa [one_div, neg_div] using this

theorem d_inv2 (r : ℝ) (hr : r ≠ 0) : HasDerivAt (fun r : ℝ => -1 / r ^ 2) (2 / r ^ 3) r := by
  have h := ((hasDerivAt_pow 2 r).inv (pow_ne_zero 2 hr)).neg
  have e : (fun r : ℝ => -1 / r ^ 2) = -(fun x : ℝ => x ^ 2)⁻¹ := by funext s; simp [neg_div, one_div]
  rw [e]; refine h.congr_deriv ?_
  push_cast; field_simp

theorem d_log (r : ℝ) (hr : r ≠ 0) : HasDerivAt Real.log (1 / r) r := by simpa [one_div] using Real.hasDerivAt_log hr

/-- L2: the Laplacian of P2/r is -6 P2/r^3 -/
theorem L2_lap (r : ℝ) (hr : r ≠ 0) : lap (fun r => 1 / r) (fun r => -1 / r ^ 2) (fun r => 2 / r ^ 3) 2 r = -6 / r ^ 3 := by
  unfold lap; field_simp; ring

/-- the round part: the potential log r has density 1/r^2 (times 1/(4 pi)) -/
theorem L2_lap0 (r : ℝ) (hr : r ≠ 0) : lap Real.log (fun r => 1 / r) (fun r => -1 / r ^ 2) 0 r = 1 / r ^ 2 := by
  unfold lap; field_simp; ring

/-- L2: put together. Weight 3/(4 pi), ball sum 2c/r, angle sum 2 pi (1/8) for l = 2: potential -(3/8) J2 P2/r, and density over the round density (9/4) J2/r -/
theorem L2_nine_quarters (J2 r : ℝ) (hr : r ≠ 0) :
    (-(3 / (4 * π)) * 2 * (2 * π * (∫ c in (0:ℝ)..1, c * ((3 * c ^ 2 - 1) / 2))) * J2) * lap (fun r => 1 / r) (fun r => -1 / r ^ 2) (fun r => 2 / r ^ 3) 2 r
      / lap Real.log (fun r => 1 / r) (fun r => -1 / r ^ 2) 0 r = 9 / 4 * J2 / r := by
  rw [L2_angle, L2_lap r hr, L2_lap0 r hr]
  have := Real.pi_ne_zero
  field_simp
  ring

/-- the round part at first order: extra mass (3/2) J0 -/
theorem L2_round_mass (J0 : ℝ) : (3 / (4 * π)) * 2 * (2 * π * ∫ c in (0:ℝ)..1, c) * J0 = 3 / 2 * J0 := by
  rw [L2_round]
  have := Real.pi_ne_zero
  field_simp
  ring

/-! Soft window exp(-s^2/2) in the weak limit: the first-order part vanishes and the second-order coefficient is 16/3. -/

/-- L3: about the centre of mass the first-order change of a soft window sums to zero (finite list of masses m at places p, slope g) -/
theorem L3_no_first_order {n : ℕ} (m p : Fin n → ℝ) (g : ℝ) (h : ∑ i, m i * p i = 0) : ∑ i, m i * (g * p i) = 0 := by
  have : ∑ i, m i * (g * p i) = g * ∑ i, m i * p i := by rw [Finset.mul_sum]; exact Finset.sum_congr rfl (fun i _ => by ring)
  rw [this, h, mul_zero]

/-- L3: completing the square for the two windows (one coordinate) -/
theorem L3_square (x z : ℝ) : z ^ 2 / 4 + (x - z) ^ 2 / 2 = 3 / 4 * (z - 2 / 3 * x) ^ 2 + x ^ 2 / 6 := by ring

/-- L3: the radius sums, Int u e^-u = 1 and Int e^-u = 1 -/
theorem L3_gamma : ∫ u in Ioi (0:ℝ), Real.exp (-u) * u ^ ((2:ℝ) - 1) = 1 := by
  rw [← Real.Gamma_eq_integral (by norm_num : (0:ℝ) < 2)]
  exact Real.Gamma_two

theorem L3_gamma1 : ∫ u in Ioi (0:ℝ), Real.exp (-u) = 1 := by simpa using integral_exp_neg_Ioi_zero

theorem d_r2 (r : ℝ) (hr : r ≠ 0) : HasDerivAt (fun r : ℝ => 1 / r ^ 2) (-2 / r ^ 3) r := by
  have h := (hasDerivAt_pow 2 r).inv (pow_ne_zero 2 hr)
  have e : (fun r : ℝ => 1 / r ^ 2) = (fun x : ℝ => x ^ 2)⁻¹ := by funext s; simp [one_div]
  rw [e]; refine h.congr_deriv ?_
  push_cast; field_simp

theorem d_r3 (r : ℝ) (hr : r ≠ 0) : HasDerivAt (fun r : ℝ => -2 / r ^ 3) (6 / r ^ 4) r := by
  have h := ((hasDerivAt_pow 3 r).inv (pow_ne_zero 3 hr)).const_mul (-2)
  have e : (fun r : ℝ => -2 / r ^ 3) = fun y => -2 * (fun x : ℝ => x ^ 3)⁻¹ y := by funext s; simp [div_eq_mul_inv]
  rw [e]; refine h.congr_deriv ?_
  push_cast; field_simp; ring

/-- L3: quarter of the quadrupole, shifted by (2/3)^2, times the radius sum 18, times 2/3 for P2, times the Laplacian of P2/r^2 (which is -4 P2/r^4): 16/3 q/r^2 -/
theorem L3_sixteen_thirds (q r : ℝ) (hr : r ≠ 0) :
    (-(1 / 4) * (2 / 3) ^ 2 * 18 * (2 / 3) * q) * lap (fun r => 1 / r ^ 2) (fun r => -2 / r ^ 3) (fun r => 6 / r ^ 4) 2 r
      / lap Real.log (fun r => 1 / r) (fun r => -1 / r ^ 2) 0 r = 16 / 3 * q / r ^ 2 := by
  rw [L2_lap0 r hr]; unfold lap
  field_simp
  ring

end HFL2

#print axioms HFL2.L1_J_pos
#print axioms HFL2.L1_eq
#print axioms HFL2.L2_nine_quarters
#print axioms HFL2.L2_balls
#print axioms HFL2.L3_sixteen_thirds
#print axioms HFL2.L3_gamma
