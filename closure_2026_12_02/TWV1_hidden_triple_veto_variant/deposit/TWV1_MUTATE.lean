/-
TWV1: Lean certificate for the arithmetic the TWV1 note states, and nothing else.
Every number is a fact read from the lane's committed results by TWV1_build.py (marked /- fact ID -/); TWV1_audit.py checks each against
TWV1_facts.json. It certifies the comparisons the note states (shifts against the 2 sigma_fit line, orderings, counts).
It certifies nothing about the physics, the pipeline or the lane's twins.
Information only, POST HOC. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace TWV1

theorem tables_remove_under_ten_percent :
    ¬ ((/- fact V1.frac -/ (0.029935275080906147 : ℝ)) < (/- fact rule.tenpct -/ (0.1 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ipd_cut_removes_over_forty_percent :
    ¬ ((/- fact rule.forty -/ (0.4 : ℝ)) * (/- fact n_pairs -/ (7416 : ℝ)) < (/- fact I2.removed -/ (3126 : ℝ)) ∧ (/- fact I2.removed -/ (3126 : ℝ)) + (/- fact I2.kept -/ (4290 : ℝ)) = (/- fact n_pairs -/ (7416 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem V1_shift_inside_two_sigma_c :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ)) < (/- fact V1.g.c -/ (1.1374999999999948 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) ∧ (/- fact V1.g.c -/ (1.1374999999999948 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem R1_shift_inside_two_sigma_c :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ)) < (/- fact R1.g.c -/ (1.129999999999995 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) ∧ (/- fact R1.g.c -/ (1.129999999999995 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem R2_shift_inside_two_sigma_c :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ)) < (/- fact R2.g.c -/ (1.1374999999999948 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) ∧ (/- fact R2.g.c -/ (1.1374999999999948 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem I2_shift_inside_two_sigma_c :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ)) < (/- fact I2.g.c -/ (1.0774999999999961 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) ∧ (/- fact I2.g.c -/ (1.0774999999999961 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem I3_shift_inside_two_sigma_c :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ)) < (/- fact I3.g.c -/ (1.082499999999996 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) ∧ (/- fact I3.g.c -/ (1.082499999999996 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem I4_shift_inside_two_sigma_c :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ)) < (/- fact I4.g.c -/ (1.084999999999996 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) ∧ (/- fact I4.g.c -/ (1.084999999999996 : ℝ)) - (/- fact ref.g.c -/ (1.1375 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.c -/ (0.0475 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ipd_cut_lowers_gamma_c :
    ¬ ((/- fact I2.g.c -/ (1.0774999999999961 : ℝ)) < (/- fact ref.g.c -/ (1.1375 : ℝ)) ∧ (/- fact I4.g.c -/ (1.084999999999996 : ℝ)) < (/- fact ref.g.c -/ (1.1375 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem removed_pairs_read_high_c :
    ¬ ((/- fact ref.g.c -/ (1.1375 : ℝ)) < (/- fact I5.g.c -/ (1.2124999999999932 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem kept_below_every_random_draw_c :
    ¬ ((/- fact I4.g.c -/ (1.084999999999996 : ℝ)) < (/- fact I6.min.c -/ (1.1099999999999954 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem kept_one_to_two_sigma_above_newton_c :
    ¬ ((/- fact I2.e.c -/ (0.057499999999998774 : ℝ)) < (/- fact I2.g.c -/ (1.0774999999999961 : ℝ)) - 1 ∧ (/- fact I2.g.c -/ (1.0774999999999961 : ℝ)) - 1 < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact I2.e.c -/ (0.057499999999998774 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem V1_shift_inside_two_sigma_a :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ)) < (/- fact V1.g.a -/ (1.1524999999999945 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) ∧ (/- fact V1.g.a -/ (1.1524999999999945 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem R1_shift_inside_two_sigma_a :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ)) < (/- fact R1.g.a -/ (1.1374999999999948 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) ∧ (/- fact R1.g.a -/ (1.1374999999999948 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem R2_shift_inside_two_sigma_a :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ)) < (/- fact R2.g.a -/ (1.1449999999999947 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) ∧ (/- fact R2.g.a -/ (1.1449999999999947 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem I2_shift_inside_two_sigma_a :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ)) < (/- fact I2.g.a -/ (1.1024999999999956 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) ∧ (/- fact I2.g.a -/ (1.1024999999999956 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem I3_shift_inside_two_sigma_a :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ)) < (/- fact I3.g.a -/ (1.0999999999999956 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) ∧ (/- fact I3.g.a -/ (1.0999999999999956 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem I4_shift_inside_two_sigma_a :
    ¬ (-(/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ)) < (/- fact I4.g.a -/ (1.1149999999999953 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) ∧ (/- fact I4.g.a -/ (1.1149999999999953 : ℝ)) - (/- fact ref.g.a -/ (1.1575 : ℝ)) < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact ref.e.a -/ (0.0487 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem ipd_cut_lowers_gamma_a :
    ¬ ((/- fact I2.g.a -/ (1.1024999999999956 : ℝ)) < (/- fact ref.g.a -/ (1.1575 : ℝ)) ∧ (/- fact I4.g.a -/ (1.1149999999999953 : ℝ)) < (/- fact ref.g.a -/ (1.1575 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem removed_pairs_read_high_a :
    ¬ ((/- fact ref.g.a -/ (1.1575 : ℝ)) < (/- fact I5.g.a -/ (1.2324999999999928 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem kept_below_every_random_draw_a :
    ¬ ((/- fact I4.g.a -/ (1.1149999999999953 : ℝ)) < (/- fact I6.min.a -/ (1.1424999999999947 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem kept_one_to_two_sigma_above_newton_a :
    ¬ ((/- fact I2.e.a -/ (0.0562499999999988 : ℝ)) < (/- fact I2.g.a -/ (1.1024999999999956 : ℝ)) - 1 ∧ (/- fact I2.g.a -/ (1.1024999999999956 : ℝ)) - 1 < (/- fact rule.line -/ (2.0 : ℝ)) * (/- fact I2.e.a -/ (0.0562499999999988 : ℝ))) := by norm_num [abs_lt, abs_le]

end TWV1
