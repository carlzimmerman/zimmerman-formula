/- MAS3 (criteria bbe641ef9d; D1 4e639e4df1, POST RESULT). `decide` on printed numbers only: A values x1000,
   separations in eps x100. Adopts nothing. -/
namespace MAS3
theorem k1_reproduced : 2369 - 2369 ≤ 5 := by decide
theorem frozen_k2_fails_on_n8 : 176 > 20 := by decide
theorem frozen_mutant_caught : 333 > 20 := by decide
theorem d1_k3_guard_rejects_frozen_n8 : 153 < 300 ∧ 153 < 500 := by decide
theorem d1_k5_step1_clears_step2_short : 3038 - 2428 < 640 ∧ 2428 - 1743 ≥ 640 := by decide
theorem d1_k5_no_faster : ¬ (2428 - 1743 ≥ 640 ∧ 3038 - 2428 ≥ 640) := by decide
theorem d1_k3_no_faster : ¬ (2416 - 1741 ≥ 640 ∧ 3035 - 2416 ≥ 640) := by decide
theorem d1_k2_pass_both : 8 ≤ 20 ∧ 17 ≤ 20 := by decide
theorem d1_words_agree : (3038 - 2428 < 640) ∧ (3035 - 2416 < 640) := by decide
end MAS3
