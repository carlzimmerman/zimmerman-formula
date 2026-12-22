/- NWT29 twin: altered statements that must not compile. T1 lets the weight leave [0,1]. T2 takes the larger end value. T3 drops the sign of the steps.
T4 puts canonical's floor under 0. Expected: exit 1, an error in each. -/
import Mathlib

namespace NWT29M

/-- T1 (false: t = 2, e1 = 1, e2 = 0, f = 2) -/
theorem max_ge_mean_any (e1 e2 t f : ℝ) (hf : f ≤ t * e1 + (1 - t) * e2) : f ≤ max e1 e2 := by
  rcases le_total e1 e2 with h | h <;> simp [h] <;> nlinarith

/-- T2 (false: a = 0, b = 1, lo = 0, hi = 1, L = 0) -/
theorem corner_max {a b L lo hi : ℝ} (h1 : lo ≤ L) (h2 : L ≤ hi) : max (a + b * lo) (a + b * hi) ≤ a + b * L := by
  rcases le_total 0 b with hb | hb <;> simp <;> constructor <;> nlinarith

/-- T3 (false: x = -1, c = 1, U = 0, g = 0) -/
theorem capped_least_any (x c U g : ℝ) (hU : x ≤ U) (hc : g ≤ c) (hg : g ≤ 0) : U * g ≤ c * x := by nlinarith

/-- T4 -/
theorem floor_under_zero : (4.996 : ℝ) < 0 := by norm_num

end NWT29M
