import Mathlib
/-! CONFORMAL (SXP2). Certifies algebra only, not that any premise is true. kappa = 1/2 stays FITTED.
la: vacuum energy, al: Newton's square, ga: the cube. chi is the breaker (compensator). -/
namespace CONFORMAL
noncomputable section
def inv (la al ga : ℝ) : ℝ := la * ga ^ 2 / al ^ 3
/-- each of the three terms is unchanged by itself: volume m^3, slope 1/m, breaker 1/m -/
theorem each_alone {m : ℝ} (hm : m ≠ 0) (J chi la al ga : ℝ) :
    m ^ 3 * (la * (chi / m) ^ 3) = la * chi ^ 3 ∧
    m ^ 3 * (al * (chi / m) * (J / m) ^ 2) = al * chi * J ^ 2 ∧
    m ^ 3 * (ga * (J / m) ^ 3) = ga * J ^ 3 := by
  refine ⟨?_, ?_, ?_⟩ <;> field_simp
/-- so is every function of slope over breaker -/
theorem any_function {m chi : ℝ} (hm : m ≠ 0) (hc : chi ≠ 0) (F : ℝ → ℝ) (J : ℝ) :
    m ^ 3 * ((chi / m) ^ 3 * F ((J / m) / (chi / m))) = chi ^ 3 * F (J / chi) := by
  have h : (J / m) / (chi / m) = J / chi := by field_simp
  rw [h]; field_simp
theorem rescale {t : ℝ} (ht : t ≠ 0) (la al ga : ℝ) :
    inv (la * t ^ 3) (al * t) ga = inv la al ga := by
  unfold inv; rw [mul_pow]; exact by
    rw [show la * t ^ 3 * ga ^ 2 = la * ga ^ 2 * t ^ 3 by ring]
    exact mul_div_mul_right _ _ (pow_ne_zero 3 ht)
theorem inv_is_s {K a : ℝ} (hK : K ≠ 0) (ha : a ≠ 0) (s : ℝ) :
    inv (s * a ^ 2 / K) (1 / (2 * K)) (1 / (3 * K * a)) = 8 * s / 9 := by
  unfold inv; field_simp; ring
/-- vacuum and Newton held, the cube alone scaled: every s > 0 is reached -/
theorem every_s {la al : ℝ} (hl : 0 < la) (ha : 0 < al) {s : ℝ} (hs : 0 < s) :
    ∃ ga : ℝ, 0 < ga ∧ inv la al ga = 8 * s / 9 := by
  have h : 0 < 8 * s / 9 * al ^ 3 / la := by positivity
  refine ⟨Real.sqrt (8 * s / 9 * al ^ 3 / la), Real.sqrt_pos.mpr h, ?_⟩
  unfold inv; rw [Real.sq_sqrt h.le]; field_simp
/-- without a breaker no vacuum energy and no square is allowed -/
theorem strict {la al : ℝ} (h1 : ∀ m : ℝ, 0 < m → m ^ 3 * la = la)
    (h2 : ∀ m : ℝ, 0 < m → m ^ 3 * (al * (1 / m) ^ 2) = al) : la = 0 ∧ al = 0 := by
  have a := h1 2 (by norm_num); have b := h2 2 (by norm_num)
  constructor <;> linarith
/-- fused reading: with r^2 = y^2 + q^2 the energy above rest is at least a square of the pull -/
theorem fused {y q r : ℝ} (hq : 0 < q) (hr : 0 ≤ r) (h : r ^ 2 = y ^ 2 + q ^ 2) :
    q / 2 * y ^ 2 ≤ r ^ 3 / 3 - q ^ 3 / 3 := by
  have hy : y ^ 2 = r ^ 2 - q ^ 2 := by linarith
  rw [hy]; nlinarith [mul_nonneg (sq_nonneg (r - q)) (by linarith : (0:ℝ) ≤ r + q / 2)]
/-- the cube at the horizon's pull -/
theorem cube_at_horizon {y : ℝ} (hy : 0 < y) (h : y ^ 3 / 3 = 3 / 2 * y ^ 2) :
    y = 9 / 2 ∧ 3 / 2 * y ^ 2 = 243 / 8 := by
  have h2 : y ^ 2 * (y - 9 / 2) = 0 := by linarith [h, (by ring : y ^ 2 * (y - 9 / 2) = 3 * (y ^ 3 / 3 - 3 / 2 * y ^ 2))]
  have : y = 9 / 2 := by
    rcases mul_eq_zero.mp h2 with h3 | h3
    · exact absurd h3 (by positivity)
    · linarith
  subst this; norm_num
/-- false twin: the square is not unchanged -/
theorem twin_false : ¬ ∀ m J : ℝ, m ≠ 0 → m ^ 3 * (J / m) ^ 2 = J ^ 2 := by
  intro h; have := h 2 1 (by norm_num); norm_num at this
end
end CONFORMAL
#print axioms CONFORMAL.each_alone
#print axioms CONFORMAL.any_function
#print axioms CONFORMAL.rescale
#print axioms CONFORMAL.inv_is_s
#print axioms CONFORMAL.every_s
#print axioms CONFORMAL.strict
#print axioms CONFORMAL.fused
#print axioms CONFORMAL.cube_at_horizon
#print axioms CONFORMAL.twin_false
