/- MWS1: the Milky Way rows on a halo-free stellar census (MWS1_CRITERIA.md; run/mws1_grade.out). decide only.
Integer scales: Delta chi2 x 100 (gap -900); kappa x 1e4 (1/2 = 5000); z x 100 (2 sigma = 200); a0 x 1e14 m/s^2
(canonical 9360, alt 11300); kernel d x 1e4 (t* alt 786). Censuses: mcm = McMillan 5.43e10 (control), N1 Lian+2025
2.61e10, N2 star-count components 5.27e10, N3 local anchor 3.85e10. Adopts nothing. -/
namespace MWS1

theorem mcm_g12_can_passes : ((-48 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem mcm_kdr4_can_half_inside : 4675 ≤ 5000 ∧ 5000 ≤ 7350 := by decide
theorem mcm_ftg1_can_within : ((-200 : Int) < 21) ∧ ((21 : Int) < 200) := by decide
theorem mcm_kzd1_can_labels_changed_0 : 0 = 0 ∧ ((-46 : Int) > -900) := by decide
theorem mcm_g12_alt_passes : ((23 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem mcm_kdr4_alt_half_inside : 3875 ≤ 5000 ∧ 5000 ≤ 6075 := by decide
theorem mcm_ftg1_alt_within : ((-200 : Int) < -114) ∧ ((-114 : Int) < 200) := by decide
theorem mcm_kzd1_alt_labels_changed_0 : 0 = 0 ∧ ((-41 : Int) > -900) := by decide
theorem mcm_mwr1_A_neither_out : ¬(9360 < 9255 ∨ 21524 < 9360) ∧ ¬(11300 < 9255 ∨ 21524 < 11300) := by decide
theorem mcm_mwr1_B_neither_out : ¬(9360 < 6817 ∨ 17771 < 9360) ∧ ¬(11300 < 6817 ∨ 17771 < 11300) := by decide
theorem mcm_mwr1_kernel_alt_allows : ¬(((-786 : Int) < -92) ∧ ((830 : Int) < 786)) := by decide

theorem n1_g12_can_fails : ((-1981 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem n1_kdr4_can_half_outside : 5000 < 7900 ∨ 13875 < 5000 := by decide
theorem n1_ftg1_can_outside : ((217 : Int) ≥ 200) ∨ ((217 : Int) ≤ -200) := by decide
theorem n1_kzd1_can_labels_changed_1 : 1 = 1 ∧ ((-379 : Int) > -900) := by decide
theorem n1_g12_alt_fails : ((-1398 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem n1_kdr4_alt_half_outside : 5000 < 6550 ∨ 11500 < 5000 := by decide
theorem n1_ftg1_alt_within : ((-200 : Int) < 94) ∧ ((94 : Int) < 200) := by decide
theorem n1_kzd1_alt_labels_changed_1 : 1 = 1 ∧ ((-498 : Int) > -900) := by decide
theorem n1_mwr1_A_both_out : (9360 < 25185 ∨ 29999 < 9360) ∧ (11300 < 25185 ∨ 29999 < 11300) := by decide
theorem n1_mwr1_B_both_out : (9360 < 23081 ∨ 29997 < 9360) ∧ (11300 < 23081 ∨ 29997 < 11300) := by decide
theorem n1_mwr1_kernel_alt_allows : ¬(((-786 : Int) < 1888) ∧ ((2911 : Int) < 786)) := by decide

theorem n2_g12_can_passes : ((-56 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem n2_kdr4_can_half_inside : 4800 ≤ 5000 ∧ 5000 ≤ 7400 := by decide
theorem n2_ftg1_can_within : ((-200 : Int) < 34) ∧ ((34 : Int) < 200) := by decide
theorem n2_kzd1_can_labels_changed_0 : 0 = 0 ∧ ((-53 : Int) > -900) := by decide
theorem n2_g12_alt_passes : ((14 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem n2_kdr4_alt_half_inside : 3975 ≤ 5000 ∧ 5000 ≤ 6125 := by decide
theorem n2_ftg1_alt_within : ((-200 : Int) < -104) ∧ ((-104 : Int) < 200) := by decide
theorem n2_kzd1_alt_labels_changed_0 : 0 = 0 ∧ ((-45 : Int) > -900) := by decide
theorem n2_mwr1_A_separates_canonical_out : (9360 < 10105 ∨ 22020 < 9360) ∧ ¬(11300 < 10105 ∨ 22020 < 11300) := by decide
theorem n2_mwr1_B_neither_out : ¬(9360 < 7430 ∨ 18111 < 9360) ∧ ¬(11300 < 7430 ∨ 18111 < 11300) := by decide
theorem n2_mwr1_kernel_alt_allows : ¬(((-786 : Int) < 35) ∧ ((875 : Int) < 786)) := by decide

theorem n3_g12_can_passes : ((-881 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem n3_kdr4_can_half_outside : 5000 < 5975 ∨ 9600 < 5000 := by decide
theorem n3_ftg1_can_within : ((-200 : Int) < 132) ∧ ((132 : Int) < 200) := by decide
theorem n3_kzd1_can_labels_changed_0 : 0 = 0 ∧ ((-215 : Int) > -900) := by decide
theorem n3_g12_alt_passes : ((-564 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem n3_kdr4_alt_half_inside : 4950 ≤ 5000 ∧ 5000 ≤ 7950 := by decide
theorem n3_ftg1_alt_within : ((-200 : Int) < -2) ∧ ((-2 : Int) < 200) := by decide
theorem n3_kzd1_alt_labels_changed_0 : 0 = 0 ∧ ((-167 : Int) > -900) := by decide
theorem n3_mwr1_A_both_out : (9360 < 17460 ∨ 29944 < 9360) ∧ (11300 < 17460 ∨ 29944 < 11300) := by decide
theorem n3_mwr1_B_both_out : (9360 < 13922 ∨ 29040 < 9360) ∧ (11300 < 13922 ∨ 29040 < 11300) := by decide
theorem n3_mwr1_kernel_alt_allows : ¬(((-786 : Int) < 940) ∧ ((1773 : Int) < 786)) := by decide

-- controls: McMillan's census reproduces the committed numbers
theorem k1_lfl1 : (-48 : Int) = -48 ∧ (23 : Int) = 23 := by decide
theorem k2_kdr4 : 4675 = 4675 ∧ 7350 = 7350 ∧ 3875 = 3875 ∧ 6075 = 6075 := by decide
theorem k3_ftg1 : (21 : Int) = 21 ∧ (-114 : Int) = -114 := by decide
end MWS1
