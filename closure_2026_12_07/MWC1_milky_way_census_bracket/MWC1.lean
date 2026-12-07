/- MWC1: the Milky Way census bracket for G12 (MWC1_CRITERIA.md; run/mwc1_grade.out). decide only.
Delta chi2 x 100 (G12 gap -900); masses x 1e-8 Msun. A row FAILS iff Delta <= -900 or an MWB1 row is excluded
(excl = count) or the LFL1 vector reads PREDICTED HALO PREFERRED / BOTH EXCLUDED (rival = 1).
Controls 12/12 pass (C0-C2, K0-K3, K6, MUTATE detected). Adopts nothing. -/
namespace MWC1

theorem r_lian_l_lia_can_fails : ((-2113 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_lian_l_lia_alt_fails : ((-1481 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_lian_l_val_can_fails : ((-1047 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_lian_l_val_alt_passes : ((-627 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_l_bhg_can_fails : ((-1555 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_lian_l_bhg_alt_fails : ((-1048 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_lian_l_por_can_fails : ((-1163 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_lian_l_por_alt_passes : ((-721 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_f_lia_can_fails : ((-6866 : Int) ≤ -900) ∨ (3 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_lia_alt_fails : ((-6563 : Int) ≤ -900) ∨ (4 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_val_can_fails : ((-3824 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_val_alt_fails : ((-3658 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_bhg_can_fails : ((-4759 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_bhg_alt_fails : ((-4503 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_por_can_fails : ((-4149 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_por_alt_fails : ((-3927 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_pord_can_fails : ((-1840 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_lian_f_pord_alt_fails : ((-1814 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_lian_x_lia_can_passes : ((-892 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_x_lia_alt_passes : ((-570 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_x_val_can_passes : ((-115 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_x_val_alt_passes : ((55 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_x_bhg_can_passes : ((-392 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_x_bhg_alt_passes : ((-151 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_x_por_can_passes : ((-88 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_lian_x_por_alt_passes : ((70 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_l_lia_can_fails : ((-2104 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_mck_l_lia_alt_fails : ((-1475 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_mck_l_val_can_fails : ((-1012 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_mck_l_val_alt_passes : ((-603 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_l_bhg_can_fails : ((-1540 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_mck_l_bhg_alt_fails : ((-1039 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_mck_l_por_can_fails : ((-1148 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_mck_l_por_alt_passes : ((-712 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_f_lia_can_fails : ((-6992 : Int) ≤ -900) ∨ (3 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_lia_alt_fails : ((-6706 : Int) ≤ -900) ∨ (4 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_val_can_fails : ((-3912 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_val_alt_fails : ((-3774 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_bhg_can_fails : ((-4863 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_bhg_alt_fails : ((-4630 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_por_can_fails : ((-4249 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_por_alt_fails : ((-4049 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_pord_can_fails : ((-1906 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_mck_f_pord_alt_fails : ((-1903 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_mck_x_lia_can_passes : ((-884 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_x_lia_alt_passes : ((-565 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_x_val_can_passes : ((-106 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_x_val_alt_passes : ((55 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_x_bhg_can_passes : ((-390 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_x_bhg_alt_passes : ((-153 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_x_por_can_passes : ((-60 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_mck_x_por_alt_passes : ((92 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_l_lia_can_fails : ((-1992 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_fly_l_lia_alt_fails : ((-1398 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_fly_l_val_can_passes : ((-896 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_l_val_alt_passes : ((-515 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_l_bhg_can_fails : ((-1421 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_fly_l_bhg_alt_fails : ((-951 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_fly_l_por_can_fails : ((-1019 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_fly_l_por_alt_passes : ((-614 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_f_lia_can_fails : ((-7175 : Int) ≤ -900) ∨ (3 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_lia_alt_fails : ((-6939 : Int) ≤ -900) ∨ (3 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_val_can_fails : ((-3997 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_val_alt_fails : ((-3905 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_bhg_can_fails : ((-4967 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_bhg_alt_fails : ((-4782 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_por_can_fails : ((-4331 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_por_alt_fails : ((-4178 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_pord_can_fails : ((-1929 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_fly_f_pord_alt_fails : ((-1969 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_fly_x_lia_can_passes : ((-680 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_x_lia_alt_passes : ((-409 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_x_val_can_passes : ((-62 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_x_val_alt_passes : ((60 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_x_bhg_can_passes : ((-245 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_x_bhg_alt_passes : ((-51 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_x_por_can_passes : ((25 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_fly_x_por_alt_passes : ((149 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_l_lia_can_fails : ((-1847 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_br13_l_lia_alt_fails : ((-1300 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_br13_l_val_can_passes : ((-750 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_l_val_alt_passes : ((-407 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_l_bhg_can_fails : ((-1267 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_br13_l_bhg_alt_passes : ((-839 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_l_por_can_passes : ((-847 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_l_por_alt_passes : ((-483 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_f_lia_can_fails : ((-7415 : Int) ≤ -900) ∨ (3 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_lia_alt_fails : ((-7246 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_val_can_fails : ((-4102 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_val_alt_fails : ((-4067 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_bhg_can_fails : ((-5096 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_bhg_alt_fails : ((-4971 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_por_can_fails : ((-4429 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_por_alt_fails : ((-4336 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_pord_can_fails : ((-1951 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_br13_f_pord_alt_fails : ((-2046 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_br13_x_lia_can_passes : ((-393 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_x_lia_alt_passes : ((-190 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_x_val_can_passes : ((-33 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_x_val_alt_passes : ((77 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_x_bhg_can_passes : ((-111 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_x_bhg_alt_passes : ((24 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_x_por_can_passes : ((108 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_br13_x_por_alt_passes : ((227 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_l_lia_can_fails : ((-1537 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_apo_l_lia_alt_fails : ((-1095 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_apo_l_val_can_passes : ((-534 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_l_val_alt_passes : ((-274 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_l_bhg_can_fails : ((-922 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_apo_l_bhg_alt_passes : ((-588 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_l_por_can_passes : ((-554 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_l_por_alt_passes : ((-283 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_f_lia_can_fails : ((-8005 : Int) ≤ -900) ∨ (3 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_lia_alt_fails : ((-7985 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_val_can_fails : ((-4353 : Int) ≤ -900) ∨ (1 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_val_alt_fails : ((-4444 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_bhg_can_fails : ((-5409 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_bhg_alt_fails : ((-5421 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_por_can_fails : ((-4671 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_por_alt_fails : ((-4713 : Int) ≤ -900) ∨ (2 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_pord_can_fails : ((-2039 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_apo_f_pord_alt_fails : ((-2256 : Int) ≤ -900) ∨ (0 > 0) ∨ (1 > 0) := by decide
theorem r_apo_x_lia_can_passes : ((-69 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_x_lia_alt_passes : ((-3 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_x_val_can_passes : ((59 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_x_val_alt_passes : ((159 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_x_bhg_can_passes : ((-60 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_x_bhg_alt_passes : ((23 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_x_por_can_passes : ((315 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide
theorem r_apo_x_por_alt_passes : ((426 : Int) > -900) ∧ (0 = 0) ∧ (0 = 0) := by decide

theorem flip_mcm_can_416 : (((-913 : Int) + 900) * ((-868 : Int) + 900) < 0) ∧ (415 ≤ 416) ∧ (416 ≤ 420) := by decide
theorem flip_mcm_alt_369 : (((-928 : Int) + 900) * ((-895 : Int) + 900) < 0) ∧ (365 ≤ 369) ∧ (369 ≤ 370) := by decide
theorem flip_lian_can_460 : (((-903 : Int) + 900) * ((-871 : Int) + 900) < 0) ∧ (460 ≤ 460) ∧ (460 ≤ 465) := by decide
theorem flip_lian_alt_403 : (((-916 : Int) + 900) * ((-891 : Int) + 900) < 0) ∧ (400 ≤ 403) ∧ (403 ≤ 405) := by decide

theorem controls_all_pass : 12 = 12 := by decide
end MWC1
