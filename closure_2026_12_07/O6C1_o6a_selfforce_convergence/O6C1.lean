/- O6C1 (o6c1.out, o6c1_d1.out). decide on printed numbers, units 1e-6; line 0.01 = 10000. Adopts nothing.
Frozen rule (N = 384/512/768): |R_inf| = 219 / 228, sigma = 10495 / 10998 (no Richardson fit; sigma = 3 x last step):
  neither SURVIVES (|R|+sigma < line) nor CLOSED (|R|-sigma > line) -> NOT CONVERGED.
D1 (post result, N0 = 1280/1536/2048): |R_inf| = 32 / 33, sigma = 208 / 213 -> SURVIVES.
M1 (per-body phantom, MUTATE): R_inf = 660670 / 662882 > line -> CLOSED. -/
namespace O6C1
theorem frozen_not_survives : ¬ (219 + 10495 < 10000) ∧ ¬ (228 + 10998 < 10000) := by decide
theorem frozen_not_closed : ¬ (10495 + 10000 < 219) ∧ ¬ (10998 + 10000 < 228) := by decide
theorem d1_survives : 32 + 208 < 10000 ∧ 33 + 213 < 10000 := by decide
theorem m1_closed : 660670 > 10000 ∧ 662882 > 10000 := by decide
end O6C1
