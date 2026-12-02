/-
DR5PRE1 MUTATE twin: every theorem below is the negation of the certified one, with the same proof; each must fail.
Every literal marked /- fact ID -/ is a value of DR5PRE1_facts.json (read from its committed source at build time by
DR5PRE1_build.py); DR5PRE1_audit.py checks each against its fact. This file certifies only the arithmetic that the deposited
text prints (exact rationals; a printed rounding is a half-open interval of half a unit in the last printed digit).
It certifies nothing about the physics or the data. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace DR5PRE1M

theorem canonical_sigma_max_is_29_over_1200 :
    ¬ (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3 = 29 / 1200) := by norm_num

theorem canonical_sigma_max_prints_about_0_024 :
    ¬ ((/- printed sigma_needed -/ (0.024 : ℚ)) - (0.0005 : ℚ) ≤ (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3) ∧ (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3) < (/- printed sigma_needed -/ (0.024 : ℚ)) + (0.0005 : ℚ)) := by norm_num

theorem canonical_newton_separation_iff_sigma_le_max :
    ¬ (∀ σ : ℚ, ((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ) ≥ 3 * σ ↔ σ ≤ (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3))) := by intro σ; constructor <;> intro h <;> linarith

theorem alt_sigma_max_is_3_over_100 :
    ¬ (((/- fact pred_alt -/ (1.0900 : ℚ)) - (1 : ℚ)) / 3 = 3 / 100) := by norm_num

theorem alt_newton_separation_iff_sigma_le_max :
    ¬ (∀ σ : ℚ, ((/- fact pred_alt -/ (1.0900 : ℚ)) - (1 : ℚ) ≥ 3 * σ ↔ σ ≤ ((/- fact pred_alt -/ (1.0900 : ℚ)) - (1 : ℚ)) / 3)) := by intro σ; constructor <;> intro h <;> linarith

theorem supported_and_excluded_are_disjoint :
    ¬ (∀ g p σ : ℚ, 0 < σ → ¬ (|g - p| < 2 * σ ∧ |g - p| ≥ 3 * σ)) := by intro g p σ hσ h; linarith [h.1, h.2]

theorem supported_reachable_at_the_max_sigma :
    ¬ (|(/- fact pred_can -/ (1.0725 : ℚ)) - (/- fact pred_can -/ (1.0725 : ℚ))| < 2 * (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3) ∧ (/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ) ≥ 3 * (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3)) := by norm_num

theorem not_separated_just_above_the_max_sigma :
    ¬ (¬ ((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ) ≥ 3 * (0.0242 : ℚ))) := by norm_num

theorem pairs_needed_round_values_between_15000_and_20000 :
    ¬ ((/- printed pairs_lo -/ (15000 : ℚ)) ≤ (2500 : ℚ) * ((/- printed clean_sfit -/ (0.06 : ℚ)) / (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3)) ^ 2 ∧ (2500 : ℚ) * ((/- printed clean_sfit -/ (0.06 : ℚ)) / (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3)) ^ 2 ≤ (/- printed pairs_hi -/ (20000 : ℚ))) := by norm_num

theorem pairs_needed_measured_clean_third_between_15000_and_20000 :
    ¬ ((/- printed pairs_lo -/ (15000 : ℚ)) ≤ (/- fact clean_n_measured -/ (2472 : ℚ)) * ((/- fact clean_s_can -/ (0.065 : ℚ)) / (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3)) ^ 2 ∧ (/- fact clean_n_measured -/ (2472 : ℚ)) * ((/- fact clean_s_can -/ (0.065 : ℚ)) / (((/- fact pred_can -/ (1.0725 : ℚ)) - (1 : ℚ)) / 3)) ^ 2 ≤ (/- printed pairs_hi -/ (20000 : ℚ))) := by norm_num

end DR5PRE1M
