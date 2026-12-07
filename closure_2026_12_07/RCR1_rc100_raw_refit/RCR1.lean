/- RCR1 (score.out, rcr1_MUTATE.out). Units: hundredths of |z| or of median |z|. decide only; no sorry, no axiom.
Canonical: G1 |z_law,p0| 1.12 < 2 -> LAW CONSISTENT AT R_e. G2: C1 needs median |z_1| >= 2 under planted p0,
got 0.81 (abs) / 0.61 (diff) -> NOT EVALUABLE. G3: C3 needs median |z_law| >= 2 under planted LCDM, got 0.50 -> NOT
EVALUABLE. MUTATE: |z| of D_diff(p0) with the planted rise 0.14 < 2 -> NOT CAUGHT -> D_diff grader NOT TRUSTED.
Alt: G1 1.30 < 2; C1 0.93 / 0.59; C3 0.33; MUTATE 0.08. Adopts nothing. -/
namespace RCR1
theorem can_G1_consistent : 112 < 200 := by decide
theorem can_G2_not_evaluable : 81 < 200 ∧ 61 < 200 := by decide
theorem can_G3_not_evaluable : 50 < 200 := by decide
theorem can_rise_not_caught : 14 < 200 := by decide
theorem alt_G1_consistent : 130 < 200 := by decide
theorem alt_G2_not_evaluable : 93 < 200 ∧ 59 < 200 := by decide
theorem alt_G3_not_evaluable : 33 < 200 := by decide
theorem alt_rise_not_caught : 8 < 200 := by decide
end RCR1
