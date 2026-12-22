import Mathlib

/-!
# NWT21: the vacuum as a graviton condensate, exact parts
Lean certifies that conclusions follow from the definitions below, not that nature or the source papers obey them.
Units: G = c = a0 = 1 for the dark part.
-/
open Real
namespace NWT21

/-- Dark lensing over dark dynamics when a share `s` of the pull is carried by radial pressure and `1 - s` by energy density:
the time part of the metric carries the whole pull, the space part only the energy density, and light adds the two halves. -/
noncomputable def lensRatio (s : ℝ) : ℝ := (1 + (1 - s)) / 2

/-- The published form (pressure only) bends light half as much as a halo with the same pull. -/
theorem published_half : lensRatio 1 = 1 / 2 := by norm_num [lensRatio]

/-- Only the member with no pressure share bends light as much as it pulls. -/
theorem full_lensing_iff (s : ℝ) : lensRatio s = 1 ↔ s = 0 := by
  unfold lensRatio; constructor <;> intro h <;> linarith

/-- For a pressure falling as `K / r ^ 2` the balance condition `p + r p' / 2` gives no sideways pressure. -/
theorem sideways_zero (K r : ℝ) (hr : r ≠ 0) :
    K / r ^ 2 + r / 2 * deriv (fun x : ℝ => K / x ^ 2) r = 0 := by
  have h : HasDerivAt (fun x : ℝ => K / x ^ 2) ((0 * r ^ 2 - K * (2 * r)) / (r ^ 2) ^ 2) r := by
    have h2 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * r) r := by simpa using hasDerivAt_pow 2 r
    exact (hasDerivAt_const r K).div h2 (pow_ne_zero 2 hr)
  rw [h.deriv]; field_simp; ring

/-- Sphere rule applied to each of two bodies at distance 1: the forces balance only for equal masses. -/
theorem pair_balance_iff (m n : ℝ) (hm : 0 < m) (hn : 0 < n) : m * √n = n * √m ↔ m = n := by
  constructor
  · intro h
    have h2 : (m * √n) ^ 2 = (n * √m) ^ 2 := by rw [h]
    rw [mul_pow, mul_pow, sq_sqrt hn.le, sq_sqrt hm.le] at h2
    have h3 : m * n * (m - n) = 0 := by nlinarith
    rcases mul_eq_zero.mp h3 with h4 | h4
    · exact absurd h4 (mul_pos hm hn).ne'
    · linarith
  · rintro rfl; rfl

/-- Cutting a body in two and adding the pulls gives more than the pull of the whole: the sphere rule cannot be summed over parts. -/
theorem not_additive (m n : ℝ) (hm : 0 < m) (hn : 0 < n) : √(m + n) < √m + √n := by
  rw [sqrt_lt' (by positivity)]
  nlinarith [sq_sqrt hm.le, sq_sqrt hn.le, mul_pos (sqrt_pos.mpr hm) (sqrt_pos.mpr hn)]

/-- Kuzmin disc in its plane, scale 1. Rule 1: mass inside `R`, pull to the centre. -/
noncomputable def rule1 (R : ℝ) : ℝ := √(1 - 1 / √(R ^ 2 + 1)) / R
/-- Rule 2: radial part of the local field `√|g_N|` along `g_N`. -/
noncomputable def rule2 (R : ℝ) : ℝ := R / (R ^ 2 + 1)

/-- Two rules that agree on spheres disagree on this disc. -/
theorem disc_not_fixed : rule1 1 ≠ rule2 1 := by
  unfold rule1 rule2
  norm_num
  intro h
  have h1 : (0:ℝ) < √2 := sqrt_pos.mpr (by norm_num)
  have h2 : √2 ^ 2 = 2 := sq_sqrt (by norm_num)
  have h3 : (√2)⁻¹ ≤ 1 := by
    rw [inv_le_one₀ h1]; nlinarith
  have h4 : 1 - (√2)⁻¹ = (1 / 2) ^ 2 := by
    rw [← sq_sqrt (sub_nonneg.mpr h3), h]
  have h5 : (√2)⁻¹ = 3 / 4 := by linarith
  have h6 : √2 = 4 / 3 := by rw [← inv_inv √2, h5]; norm_num
  rw [h6] at h2; norm_num at h2

/-- The sphere rule `y + √y` lies above the law `g ^ 2 = y (1 + g)` at every strength. -/
theorem above_law (y g : ℝ) (hy : 0 < y) (hg : 0 < g) (law : g ^ 2 = y * (1 + g)) : g < y + √y := by
  have hs : 0 < √y := sqrt_pos.mpr hy
  have h2 : √y ^ 2 = y := sq_sqrt hy.le
  by_contra h
  push Not at h
  have : 0 < y * √y := mul_pos hy hs
  nlinarith [mul_nonneg (sub_nonneg.mpr h) hg.le, mul_nonneg (sub_nonneg.mpr h) hs.le]

end NWT21
#print axioms NWT21.published_half
#print axioms NWT21.full_lensing_iff
#print axioms NWT21.sideways_zero
#print axioms NWT21.pair_balance_iff
#print axioms NWT21.not_additive
#print axioms NWT21.disc_not_fixed
#print axioms NWT21.above_law
