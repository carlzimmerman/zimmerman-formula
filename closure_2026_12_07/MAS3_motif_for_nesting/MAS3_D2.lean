/- MAS3 D2 (criteria 81e348ad13, POST RESULT). `decide` on printed numbers only: A x1000. Adopts nothing. -/
namespace MAS3D2
theorem k5_faster : 2499 - 1743 ≥ 640 ∧ 3233 - 2499 ≥ 640 := by decide
theorem k3_faster : 2474 - 1741 ≥ 640 ∧ 3186 - 2474 ≥ 640 := by decide
theorem k2_pass_both : 7 ≤ 20 ∧ 18 ≤ 20 := by decide
theorem k4_guard_holds : 508 ≥ 500 ∧ 750 ≥ 300 := by decide
theorem second_step_beats_lambda01 : 3233 - 2499 > 3038 - 2428 ∧ 3186 - 2474 > 3035 - 2416 := by decide
end MAS3D2
