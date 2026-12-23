/- TCL1 A1 altered statements, proved false -/
import Mathlib
namespace TCL1A1M
/-- altered: without "the pressure falls outward" the push may beat the pull (rho 1, a0 1, E 2, K + b = 1, dP = 1) -/
theorem no_pressure_condition_false : ¬ ∀ rho a0 E K b dP : ℝ, 0 < rho → 0 < a0 → rho * (a0 * E - a0 * (K + b)) = dP → E ≤ K + b := by
  intro h; have h1 := h 1 1 2 (1 / 2) (1 / 2) 1 one_pos one_pos (by norm_num); norm_num at h1
/-- altered: the ceiling alone does not give the law's bound (K = 9/10, E = 9, b = 7/10) -/
theorem ceiling_is_not_enough_false : ¬ ∀ K b E : ℝ, 0 ≤ b → 0 ≤ E → K = E / (1 + E) → K ^ 2 + b * K ≤ b := by
  intro h; have h1 := h (9 / 10) (7 / 10) 9 (by norm_num) (by norm_num) (by norm_num); norm_num at h1
/-- altered: a bound at half the law is false (b = 1/2 allows K = 1/2) -/
theorem half_law_false : ¬ ∀ K b E : ℝ, 0 ≤ b → 0 ≤ E → K = E / (1 + E) → E ≤ K + b → 2 * (K ^ 2 + b * K) ≤ b := by
  intro h; have h1 := h (1 / 2) (1 / 2) 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at h1
/-- altered: for radial streams "P falls outward" is not enough (r = 1, P 1 with slope -1: r^2 P has slope +1; rho 1, a0 1, K = b = 1/2, E = 2) -/
theorem radial_P_is_not_enough_false : ¬ ∀ rho a0 E K b r P dP : ℝ, 0 < rho → 0 < a0 → 0 < r → 0 < P → rho * (a0 * E - a0 * (K + b)) = (2 * r * P + r ^ 2 * dP) / r ^ 2 → dP ≤ 0 → E ≤ K + b := by
  intro h; have h1 := h 1 1 2 (1 / 2) (1 / 2) 1 1 (-1) one_pos one_pos one_pos one_pos (by norm_num) (by norm_num); norm_num at h1
end TCL1A1M
#print axioms TCL1A1M.no_pressure_condition_false
#print axioms TCL1A1M.ceiling_is_not_enough_false
#print axioms TCL1A1M.half_law_false
#print axioms TCL1A1M.radial_P_is_not_enough_false
