/-
CLS1 MUTATE twin: every theorem below is the negation of the certified one, with the same proof; each must fail.
Every literal marked /- fact ID -/ is a value of CLS1_facts.json (read from its committed source at build time by
CLS1_build.py); CLS1_audit.py checks each against its fact. This file certifies only the arithmetic that the deposited
text prints (exact rationals; a printed rounding is a half-open interval of half a unit in the last printed digit).
It certifies nothing about the physics or the data. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace CLS1M

theorem distance_to_newton_canonical_prints_2_9 :
    ¬ ((/- printed d_newton_can -/ (2.9 : ℚ)) - (0.05 : ℚ) ≤ ((/- fact g_can -/ (1.1375 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) / (/- fact s_can -/ (0.0475 : ℚ)) ∧ ((/- fact g_can -/ (1.1375 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) / (/- fact s_can -/ (0.0475 : ℚ)) < (/- printed d_newton_can -/ (2.9 : ℚ)) + (0.05 : ℚ)) := by norm_num

theorem distance_to_newton_alt_prints_3_2 :
    ¬ ((/- printed d_newton_alt -/ (3.2 : ℚ)) - (0.05 : ℚ) ≤ ((/- fact g_alt -/ (1.1575 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) / (/- fact s_alt -/ (0.0487 : ℚ)) ∧ ((/- fact g_alt -/ (1.1575 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) / (/- fact s_alt -/ (0.0487 : ℚ)) < (/- printed d_newton_alt -/ (3.2 : ℚ)) + (0.05 : ℚ)) := by norm_num

theorem distance_to_anchor_canonical_prints_0_5 :
    ¬ ((/- printed d_anchor_can -/ (0.5 : ℚ)) - (0.05 : ℚ) ≤ ((/- fact anchor_can -/ (1.1614 : ℚ)) - (/- fact g_can -/ (1.1375 : ℚ))) / (/- fact s_can -/ (0.0475 : ℚ)) ∧ ((/- fact anchor_can -/ (1.1614 : ℚ)) - (/- fact g_can -/ (1.1375 : ℚ))) / (/- fact s_can -/ (0.0475 : ℚ)) < (/- printed d_anchor_can -/ (0.5 : ℚ)) + (0.05 : ℚ)) := by norm_num

theorem distance_to_anchor_alt_prints_0_7 :
    ¬ ((/- printed d_anchor_alt -/ (0.7 : ℚ)) - (0.05 : ℚ) ≤ ((/- fact anchor_alt -/ (1.1917 : ℚ)) - (/- fact g_alt -/ (1.1575 : ℚ))) / (/- fact s_alt -/ (0.0487 : ℚ)) ∧ ((/- fact anchor_alt -/ (1.1917 : ℚ)) - (/- fact g_alt -/ (1.1575 : ℚ))) / (/- fact s_alt -/ (0.0487 : ℚ)) < (/- printed d_anchor_alt -/ (0.7 : ℚ)) + (0.05 : ℚ)) := by norm_num

theorem mg_target_gap_is_0_0005 :
    ¬ (|(/- fact g_can -/ (1.1375 : ℚ)) - (/- fact mg_target -/ (1.137 : ℚ))| = (/- printed mg_gap -/ (0.0005 : ℚ))) := by norm_num [abs_of_pos]

theorem excess_about_15_percent :
    ¬ (|100 * ((/- fact g_can -/ (1.1375 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) - (/- printed pct_excess -/ (15 : ℚ))| ≤ (1.5 : ℚ) ∧ |100 * ((/- fact g_alt -/ (1.1575 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) - (/- printed pct_excess -/ (15 : ℚ))| ≤ (1.5 : ℚ)) := by norm_num [abs_le]

theorem full_error_distance_canonical_prints_2_19 :
    ¬ ((/- printed full_can -/ (2.19 : ℚ)) - (0.005 : ℚ) ≤ ((/- fact g_can -/ (1.1375 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) / (/- fact sb_can -/ (0.0629 : ℚ)) ∧ ((/- fact g_can -/ (1.1375 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) / (/- fact sb_can -/ (0.0629 : ℚ)) < (/- printed full_can -/ (2.19 : ℚ)) + (0.005 : ℚ)) := by norm_num

theorem full_error_distance_alt_prints_2_75 :
    ¬ ((/- printed full_alt -/ (2.75 : ℚ)) - (0.005 : ℚ) ≤ ((/- fact g_alt -/ (1.1575 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) / (/- fact sb_alt -/ (0.0572 : ℚ)) ∧ ((/- fact g_alt -/ (1.1575 : ℚ)) - (/- fact newton_ref -/ (1.000 : ℚ))) / (/- fact sb_alt -/ (0.0572 : ℚ)) < (/- printed full_alt -/ (2.75 : ℚ)) + (0.005 : ℚ)) := by norm_num

theorem mw_a0_canonical_prints_1_09e_10 :
    ¬ ((/- printed mw_a0 -/ (1.09e-10 : ℚ)) - (0.005e-10 : ℚ) ≤ (/- fact a0_can -/ (9.360e-11 : ℚ)) * (/- fact kbest_can -/ (0.580 : ℚ)) / (0.5 : ℚ) ∧ (/- fact a0_can -/ (9.360e-11 : ℚ)) * (/- fact kbest_can -/ (0.580 : ℚ)) / (0.5 : ℚ) < (/- printed mw_a0 -/ (1.09e-10 : ℚ)) + (0.005e-10 : ℚ)) := by norm_num

theorem mw_a0_alt_prints_1_09e_10 :
    ¬ ((/- printed mw_a0 -/ (1.09e-10 : ℚ)) - (0.005e-10 : ℚ) ≤ (/- fact a0_alt -/ (1.130e-10 : ℚ)) * (/- fact kbest_alt -/ (0.4825 : ℚ)) / (0.5 : ℚ) ∧ (/- fact a0_alt -/ (1.130e-10 : ℚ)) * (/- fact kbest_alt -/ (0.4825 : ℚ)) / (0.5 : ℚ) < (/- printed mw_a0 -/ (1.09e-10 : ℚ)) + (0.005e-10 : ℚ)) := by norm_num

end CLS1M
