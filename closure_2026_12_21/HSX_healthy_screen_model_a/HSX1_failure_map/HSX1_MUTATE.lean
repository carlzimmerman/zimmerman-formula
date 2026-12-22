/-
HSX1 MUTATE twin: each statement altered to a false one; every theorem must fail. HSX1: three inequalities behind the map of SHO30's failures. Premises are SHO30's formulas, written as hypotheses:
the moving-body condition lambda >= 2 b^2 / (R - 3 b^2) with R = tol / (1 + (1 + tol) W), b = v / c (SHO30 sho30.py line 88);
the clock wave speed cs^2 = lambda / (W (2 + 3 lambda)); the clock-borne long-wave rate^2 = mu^2 lambda / (2 + 3 lambda) (C5_health).
Numbers: growth bound lambda <= 5.4e-6 (SHO30 M3); W >= 9 for Newtonian fields <= 0.01 a0; 600 km/s gives b^2 >= 4e-6;
static energy needs lambda >= 1.6e-6; form B's mu_K / H0 is about 4.4e12, so mu >= 1e6 H is a weak premise.
Says nothing about nature. Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/HSX_healthy_screen_model_a/HSX1_failure_map/HSX1.lean
-/
import Mathlib

namespace HSX1_MUTATE

/-- at a growth-safe lambda, a galaxy at 600 km/s in a field <= 0.01 a0 misses the moving-body condition:
    lambda (R - 3 b^2) < 2 b^2, i.e. lambda is below the needed 2 b^2 / (R - 3 b^2) whenever R > 3 b^2 -/
theorem moving_fails_at_growth_bound {lam W b2 : ℝ} (hl : 0 < lam) (hg : lam ≤ 1e-2) (hW : 9 ≤ W) (hb : 4e-6 ≤ b2) :
    lam * (0.1 / (1 + 1.1 * W) - 3 * b2) < 2 * b2 := by
  have hden : 10.9 ≤ 1 + 1.1 * W := by linarith
  have hR : 0.1 / (1 + 1.1 * W) ≤ 0.1 / 10.9 := by
    apply div_le_div_of_nonneg_left (by norm_num) (by norm_num) hden
  have hR' : 0.1 / (1 + 1.1 * W) ≤ 0.01 := le_trans hR (by norm_num)
  have h1 : lam * (0.1 / (1 + 1.1 * W) - 3 * b2) ≤ lam * 0.01 := by
    apply mul_le_mul_of_nonneg_left _ hl.le
    nlinarith
  nlinarith

/-- the same lambda gives a clock wave slower than 600 km/s: cs^2 = lambda / (W (2 + 3 lambda)) < b^2 -/
theorem clock_slower_than_galaxies {lam W b2 : ℝ} (hl : 0 < lam) (hg : lam ≤ 5.4e-6) (hW : 1e-2 ≤ W) (hb : 4e-6 ≤ b2) :
    lam / (W * (2 + 3 * lam)) < b2 := by
  have hpos : 0 < W * (2 + 3 * lam) := by positivity
  rw [div_lt_iff₀ hpos]
  nlinarith

/-- a clock-borne cold component grows faster than H for every lambda that static energy needs -/
theorem clock_borne_too_fast {lam mu H : ℝ} (hH : 0 < H) (hl : 1e-30 ≤ lam) (hl1 : lam ≤ 1) (hmu : 1e6 * H ≤ mu) :
    H ^ 2 < mu ^ 2 * (lam / (2 + 3 * lam)) := by
  have hq : 3.2e-7 ≤ lam / (2 + 3 * lam) := by
    rw [le_div_iff₀ (by linarith)]
    nlinarith
  have hm : (1e6 * H) ^ 2 ≤ mu ^ 2 := by
    apply pow_le_pow_left₀ (by positivity) hmu
  have hH2 : 0 < H ^ 2 := by positivity
  nlinarith

end HSX1_MUTATE

#print axioms HSX1_MUTATE.moving_fails_at_growth_bound
#print axioms HSX1_MUTATE.clock_slower_than_galaxies
#print axioms HSX1_MUTATE.clock_borne_too_fast
