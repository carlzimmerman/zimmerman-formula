/-
DR4XA1: Lean certificate for the arithmetic the DR4XA1 note states, and nothing else.
Every number is a fact read from the cited lanes' committed outputs by DR4XA1_build.py (marked /- fact ID -/); DR4XA1_audit.py checks each against
DR4XA1_facts.json. It certifies the comparisons the note states (sigma ratios, margins, orderings). It certifies nothing
about the physics, the lanes' code paths or their twins.
POST HOC, information only. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace DR4XA1

theorem registered_below_three_sigma_c :
    ¬ (0 < (/- fact reg.gamma.c -/ (1.1375 : ℝ)) - 1 ∧ (/- fact reg.gamma.c -/ (1.1375 : ℝ)) - 1 < (/- fact rule.reg_sig -/ (3.0 : ℝ)) * (/- fact reg.sigma.c -/ (0.06291114766080752 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem shell_below_250pc_c :
    ¬ ((/- fact cs1.gamma.c -/ (1.0525 : ℝ)) < (/- fact reg.gamma.c -/ (1.1375 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem clean_third_near_newton_c :
    ¬ (|(/- fact reg.clean_third.c -/ (1.0649999999999964 : ℝ)) - 1| < (/- fact rule.near_newton -/ (2.0 : ℝ)) * (/- fact reg.clean_third_err.c -/ (0.06499999999999856 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem bright_pairs_near_newton_c :
    ¬ (|(/- fact bf1.bright.c -/ (0.03340521107390492 : ℝ))| < (/- fact rule.near_newton -/ (2.0 : ℝ)) * (/- fact bf1.bright_err.c -/ (0.039629974262939564 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem noise_small_c :
    ¬ ((/- fact nz1.frac.c -/ (0.061 : ℝ)) < (/- fact rule.noise_small -/ (0.1 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem registered_below_three_sigma_a :
    ¬ (0 < (/- fact reg.gamma.a -/ (1.1575 : ℝ)) - 1 ∧ (/- fact reg.gamma.a -/ (1.1575 : ℝ)) - 1 < (/- fact rule.reg_sig -/ (3.0 : ℝ)) * (/- fact reg.sigma.a -/ (0.05719868879616002 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem shell_below_250pc_a :
    ¬ ((/- fact cs1.gamma.a -/ (1.045 : ℝ)) < (/- fact reg.gamma.a -/ (1.1575 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem clean_third_near_newton_a :
    ¬ (|(/- fact reg.clean_third.a -/ (1.0774999999999961 : ℝ)) - 1| < (/- fact rule.near_newton -/ (2.0 : ℝ)) * (/- fact reg.clean_third_err.a -/ (0.05874999999999875 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem bright_pairs_near_newton_a :
    ¬ (|(/- fact bf1.bright.a -/ (0.04886464361023817 : ℝ))| < (/- fact rule.near_newton -/ (2.0 : ℝ)) * (/- fact bf1.bright_err.a -/ (0.04290949552600808 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem noise_small_a :
    ¬ ((/- fact nz1.frac.a -/ (0.052 : ℝ)) < (/- fact rule.noise_small -/ (0.1 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem close_pool_excess_six_sigma :
    ¬ (5.95 * (/- fact sx1.close.err -/ (0.0062606130790925415 : ℝ)) ≤ (/- fact sx1.close.val -/ (0.03767564601804231 : ℝ)) ∧ (/- fact sx1.close.val -/ (0.03767564601804231 : ℝ)) ≤ 6.05 * (/- fact sx1.close.err -/ (0.0062606130790925415 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem close_vs_wide_below_two_sigma :
    ¬ (|(/- fact sx1.diff -/ (0.0168 : ℝ))| < (/- fact rule.near_newton -/ (2.0 : ℝ)) * (/- fact sx1.diff_err -/ (0.010954419721454165 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem flat_offset_present :
    ¬ ((/- fact rule.reg_sig -/ (3.0 : ℝ)) * (/- fact of1.rho0_err -/ (0.004345662385345571 : ℝ)) ≤ (/- fact of1.rho0 -/ (0.09037500000000001 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem rise_about_four_sigma :
    ¬ (4.05 * (/- fact ux1.rise_err -/ (0.007706077992194513 : ℝ)) ≤ (/- fact ux1.rise -/ (0.0317877099781186 : ℝ)) ∧ (/- fact ux1.rise -/ (0.0317877099781186 : ℝ)) ≤ 4.15 * (/- fact ux1.rise_err -/ (0.007706077992194513 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem clean_pairs_rise_below_three_sigma :
    ¬ ((/- fact cp1.R0 -/ (0.01667919569680421 : ℝ)) < (/- fact rule.reg_sig -/ (3.0 : ℝ)) * (/- fact cp1.R0_err -/ (0.021063971159572224 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem separation_beats_angle :
    ¬ ((/- fact ct1.D_ts -/ (-32.037030785863045 : ℝ)) ≤ -(/- fact rule.margin -/ (9.0 : ℝ)) ∧ (/- fact ct1.D_ts_second -/ (-31.29132579673381 : ℝ)) ≤ -(/- fact rule.margin -/ (9.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem faint_star_and_ruwe_beat_both :
    ¬ ((/- fact rule.margin -/ (9.0 : ℝ)) ≤ (/- fact ct1.margin_Gfaint -/ (31.195480128801307 : ℝ)) ∧ (/- fact rule.margin -/ (9.0 : ℝ)) ≤ (/- fact ct1.margin_RUWE -/ (9.433897724774056 : ℝ)) ∧ (/- fact ct1.margin_RUWE -/ (9.433897724774056 : ℝ)) < (/- fact ct1.margin_Gfaint -/ (31.195480128801307 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem frame_term_small :
    ¬ ((/- fact fr1.kms150 -/ (0.004 : ℝ)) < (/- fact fr1.kms375 -/ (0.011 : ℝ)) ∧ (/- fact fr1.kms375 -/ (0.011 : ℝ)) < (/- fact rule.frame_small -/ (0.02 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem frame_word_undecided :
    ¬ ((/- fact rule.fr_lo -/ (2.0 : ℝ)) ≤ (/- fact fr1.x13_sigma -/ (2.062267625917619 : ℝ)) ∧ (/- fact fr1.x13_sigma -/ (2.062267625917619 : ℝ)) < (/- fact rule.fr_hi -/ (5.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem motion_change_three_sigma :
    ¬ ((/- fact rule.reg_sig -/ (3.0 : ℝ)) ≤ (/- fact pma1.rb_sigma -/ (3.02 : ℝ)) ∧ (/- fact pma1.rb_sigma -/ (3.02 : ℝ)) < 3.05) := by norm_num [abs_lt, abs_le]

theorem quality_above_acceleration :
    ¬ ((/- fact bt1.zA -/ (2.8699414813208124 : ℝ)) < (/- fact rule.reg_sig -/ (3.0 : ℝ)) ∧ (/- fact rule.reg_sig -/ (3.0 : ℝ)) ≤ (/- fact bt1.zQ -/ (4.56471728713152 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem boost_below_three_sigma :
    ¬ ((/- fact jm1.boost_sigma_lo -/ (2.0 : ℝ)) ≤ (/- fact jm1.boost_sigma_hi -/ (2.75 : ℝ)) ∧ (/- fact jm1.boost_sigma_hi -/ (2.75 : ℝ)) < (/- fact rule.reg_sig -/ (3.0 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem companion_term_removes_two_thirds :
    ¬ (3 * (/- fact of1.rho_d -/ (0.028871226261615934 : ℝ)) ≤ (/- fact of1.rho0 -/ (0.09037500000000001 : ℝ))) := by norm_num [abs_lt, abs_le]

theorem frame_term_below_companion_velocity :
    ¬ (5 * (/- fact fr1.kms375 -/ (0.011 : ℝ)) < (/- fact of1.sigma_d -/ (0.06972026002816932 : ℝ))) := by norm_num [abs_lt, abs_le]

end DR4XA1
