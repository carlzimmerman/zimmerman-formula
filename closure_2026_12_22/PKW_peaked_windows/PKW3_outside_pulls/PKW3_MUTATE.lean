import Mathlib

/-!
# TWIN with altered, false statements: must NOT compile. PKW3: outside pulls in the peaked-window law

Lean certifies that the conclusions follow from the premises, not the premises (the energy, the data, the numbers).
`r1, r2` are the smoothed densities of a system and of its neighbour in one window, `c1, c2` their peakedness.
Because `c = - s Lap(rho) / (3 rho)`, the pair has the density-weighted mean of the two.
-/

namespace PKW3
open Real

/-- **The peakedness of a pair** is the density-weighted mean. `q` is the Laplacian. -/
theorem pair_is_weighted_mean (s r1 r2 q1 q2 : ℝ) (h1 : 0 < r1) (h2 : 0 < r2) :
    -s * (q1 + q2) / (3 * (r1 + r2)) = (r1 * (-s * q1 / (3 * r1)) + r2 * (-s * q2 / (3 * r2))) / (r1 * r2) := by
  have : r1 + r2 ≠ 0 := by positivity
  field_simp; ring

/-- **A neighbour's tail spoils a lump.** In the neighbour's far tail (`c2 ≤ 0`) the pair is less peaked than the lone lump. -/
theorem tail_spoils (r1 r2 c1 c2 : ℝ) (h1 : 0 < r1) (h2 : 0 < r2) (hc1 : 0 < c1) (hc2 : c2 ≤ 0) :
    (r1 * c1 + r2 * c2) / (r1 + r2) > c1 := by
  rw [gt_iff_lt, lt_div_iff₀ (by positivity)]
  nlinarith [mul_nonneg h2.le (neg_nonneg.mpr hc2), mul_pos h2 hc1]

/-- **It switches the window off** when the tail wins, whatever the power `m ≥ 1`. -/
theorem tail_switches_off (r1 r2 c1 c2 : ℝ) (m : ℕ) (hm : m ≠ 0) (h1 : 0 < r1) (h2 : 0 < r2)
    (h : r1 * c1 ≤ r2 * (-c2)) : (max ((r1 * c1 + r2 * c2) / (r1 + r2)) 0) ^ m = 1 := by
  have : (r1 * c1 + r2 * c2) / (r1 + r2) ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) (by positivity)
  rw [max_eq_right this]; exact (zero_pow hm : (0 : ℝ) ^ m = 0)

/-- **An even medium costs its cube.** With a share `x` of even matter (`c = 0`) a lump of peakedness 1 keeps `(1 - x)^m`:
the higher the power, the more is lost. -/
theorem higher_power_loses_more (x : ℝ) (m : ℕ) (h0 : 0 < x) (h1 : x < 1) : (1 - x) ^ m < (1 - x) ^ (m + 1) := by
  have : 0 < (1 - x) ^ m := pow_pos (by linarith) m
  rw [pow_succ]; nlinarith

/-- **To first order the loss is `m` times the share** (never more than that). -/
theorem loss_at_most (x : ℝ) (m : ℕ) (h1 : x ≤ 1) : 1 - (1 - x) ^ m ≤ x := by
  have := one_add_mul_le_pow (show (-2 : ℝ) ≤ -x by linarith) m
  have e : (1 + -x) ^ m = (1 - x) ^ m := by ring
  rw [e] at this; linarith

/-- **The Sun without a cut.** The extra pull `(y + √(y²+4y))/2 - y` is above 1/2 (in units of `a0`) for every Newtonian pull `y ≥ 1`. -/
theorem no_cut_no_rest (y : ℝ) (hy : 1 ≤ y)  : 1 < (y + sqrt (y ^ 2 + 4 * y)) / 2 - y := by
  have : y + 1 < sqrt (y ^ 2 + 4 * y) := by
    rw [lt_sqrt (by linarith)]; nlinarith
  linarith

end PKW3

#print axioms PKW3.pair_is_weighted_mean
#print axioms PKW3.tail_spoils
#print axioms PKW3.tail_switches_off
#print axioms PKW3.higher_power_loses_more
#print axioms PKW3.loss_at_most
#print axioms PKW3.no_cut_no_rest
