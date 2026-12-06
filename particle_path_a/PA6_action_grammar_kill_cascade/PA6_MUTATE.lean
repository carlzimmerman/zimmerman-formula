-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PA6 MUTATE (every theorem planted false; must fail to compile). PA6 certificate (particle_path_a/PA6_action_grammar_kill_cascade): the threshold comparisons and counts the result rests
on, with the numbers as printed in pa6_cascade.out / weyl_audit.out (rounded as printed). Arithmetic only.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

-- SPARC line 0.0660: form B law-only passes (full sample), its s x 2 twin and Newtonian fail; F capacity lower bounds fail
theorem sparc_words :
    (0.0660 : ℝ) ≤ 0.056047 ∧ (0.055826 : ℝ) ≤ 0.0660 ∧ (0.0660 : ℝ) < 0.0692 ∧ (0.0660 : ℝ) < 0.0812 ∧
    (0.0660 : ℝ) < 0.2528 ∧ (0.0660 : ℝ) < 0.1711 ∧ (0.0660 : ℝ) < 0.1101 := by norm_num

-- ellipticals line 0.15: form B law-only fails on both footings
theorem elliptical_words : (0.210 : ℝ) < 0.15 ∧ (0.15 : ℝ) < 0.189 := by norm_num

-- Tier 1: Delta N_eff = xi^4 against 0.3; thermal exceeds by 10/3; xi = 0.74 meets; Jeans ratios against 1
theorem neff_words : (1 : ℝ) / 0.3 = 10 / 3 ∧ (0.3 : ℝ) < 0.74 ^ 4 ∧ (0.3 : ℝ) < 1 ^ 4 := by norm_num
theorem jeans_words : (1 : ℝ) < 70.3 ∧ (1 : ℝ) < 21.1 ∧ (1 : ℝ) < 4.4 ∧ (1 : ℝ) < 0.996 ∧ (0.113 : ℝ) ≤ 1 := by norm_num

-- K speed along the gradient: c^2 = 1 + L with L = dln mu / dln x > 0 is superluminal
theorem k_superluminal (Lg : ℝ) (h : 0 < Lg) : 1 + Lg ≤ 1 := by linarith

-- Weyl two-pole family: far-field dynamics (4/3) A - 1/3 and lensing; A <= 1 (healthy) never exceeds GR
theorem weyl_far (A : ℝ) (h : A ≤ 1) : (4 / 3 : ℝ) * A - 1 / 3 < 1 / 3 := by linarith
theorem weyl_numbers : (4 / 3 : ℝ) * 0.8 - 1 / 3 = 11 / 16 ∧ (4 / 3 : ℝ) * 2 - 1 / 3 = 7 / 3 := by norm_num
-- the flat-curve length sqrt(GM/a0) differs by sqrt(600) between 1e8 and 6e10 Msun: 24.4 < sqrt 600 < 24.5
theorem weyl_length_ratio : (24.5 : ℝ) ^ 2 < 600 ∧ (600 : ℝ) < 24.5 ^ 2 := by norm_num

-- counts per footing: 115 genomes = 107 with a computed FAIL + 1 with a rule-only FAIL + 7 without any FAIL
theorem counts : (107 : ℕ) + 1 + 7 = 116 ∧ 0 < 7 := by norm_num
