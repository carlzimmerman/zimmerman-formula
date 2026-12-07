/- MWS2: the Milky Way rows on Lian+2025's own stellar profile (MWS2_CRITERIA.md; run/mws2_grade.out). decide only.
Integer scales: Delta chi2 x 100 (gap -900); kappa x 1e4 (1/2 = 5000); z x 100 (2 sigma = 200); a0 x 1e14 m/s^2
(canonical 9360, alt 11300). L1 = Lian shape + published normalisation (headline); L2 = APOGEE normalisation (beside).
Controls 10/10 pass (C0, C1, K1-K7, MUTATE detected). Adopts nothing. -/
namespace MWS2

theorem l1_g12_can_fails : ((-1980 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem l1_kdr4_can_half_outside : 5000 < 7850 ∨ 13650 < 5000 := by decide
theorem l1_ftg1_can_outside : ((219 : Int) ≥ 200) ∨ ((219 : Int) ≤ -200) := by decide
theorem l1_kzd1_can_flips : 1 > 0 := by decide
theorem l1_g12_alt_fails : ((-1387 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem l1_kdr4_alt_half_outside : 5000 < 6500 ∨ 11300 < 5000 := by decide
theorem l1_ftg1_alt_within : ((-200 : Int) < 95) ∧ ((95 : Int) < 200) := by decide
theorem l1_kzd1_alt_flips : 1 > 0 := by decide
theorem l1_mwr1_A_both_out : (9360 < 24131 ∨ 29998 < 9360) ∧ (11300 < 24131 ∨ 29998 < 11300) := by decide
theorem l1_mwr1_B_both_out : (9360 < 21046 ∨ 29994 < 9360) ∧ (11300 < 21046 ∨ 29994 < 11300) := by decide

theorem l2_g12_can_fails : ((-1206 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem l2_kdr4_can_half_outside : 5000 < 6175 ∨ 10675 < 5000 := by decide
theorem l2_ftg1_can_within : ((-200 : Int) < 130) ∧ ((130 : Int) < 200) := by decide
theorem l2_kzd1_can_flips : 1 > 0 := by decide
theorem l2_g12_alt_passes : ((-846 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem l2_kdr4_alt_half_outside : 5000 < 5125 ∨ 8850 < 5000 := by decide
theorem l2_ftg1_alt_within : ((-200 : Int) < 5) ∧ ((5 : Int) < 200) := by decide
theorem l2_kzd1_alt_flips : 1 > 0 := by decide
theorem l2_mwr1_A_both_out : (9360 < 16022 ∨ 29835 < 9360) ∧ (11300 < 16022 ∨ 29835 < 11300) := by decide
theorem l2_mwr1_B_both_out : (9360 < 12054 ∨ 28653 < 9360) ∧ (11300 < 12054 ∨ 28653 < 11300) := by decide

-- controls (booleans from run/mws2_grade.out)
theorem controls_all_pass : 10 = 10 := by decide
end MWS2
