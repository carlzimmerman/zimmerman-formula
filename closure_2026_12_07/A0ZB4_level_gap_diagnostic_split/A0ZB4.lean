/- A0ZB4 gates and words (a0zb4.out). Counts are out of 200 realisations (pass threshold >= 140 right, <= 20 wrong).
P1 (AD +30 %): 27 negative, 1 positive -> FAIL -> Split 1 NOT TRUSTED.
P2 (mass +0.08): 146 mass, 10 flat -> PASS.  P3 (a0 x 0.70): 74 flat, 53 mass -> FAIL -> Split 2 NOT TRUSTED.
MUTATE P2: 0 mass of 200 -> FAIL, as required.
Information (not a word): F_can S1b CI [-1086, -661] in 1e-3, upper end < 0. decide only. Adopts nothing. -/
namespace A0ZB4
theorem P1_fails : ¬ (27 ≥ 140 ∧ 1 ≤ 20) := by decide
theorem P2_passes : 146 ≥ 140 ∧ 10 ≤ 20 := by decide
theorem P3_fails : ¬ (74 ≥ 140 ∧ 53 ≤ 20) := by decide
theorem mutate_P2_fails : ¬ (0 ≥ 140) := by decide
theorem Fcan_S1b_negative : (-661 : Int) < 0 := by decide
end A0ZB4
