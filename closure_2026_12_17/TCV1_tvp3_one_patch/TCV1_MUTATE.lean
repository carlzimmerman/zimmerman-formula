/-
  TCV1 / TSC1 — MUTATE twin (every theorem false; must fail) for the one-patch lanes (TSC1 closure_2026_12_17/TSC1_tvp_a0_scatter,
  TCV1 closure_2026_12_17/TCV1_tvp3_one_patch). Certifies algebra only: no physics, no number from a
  Monte Carlo, no label. The thermal correlator, the polygamma spread and the Monte Carlo variances are
  not certified here.
    * thermal_length       : hbar c / (k_B T_dS) = 2 pi c / H when k_B T_dS = hbar H / (2 pi)
    * xi_zero              : (1/(2 pi^2)) * (pi^2/6) = 1/12  (one-point thermal correlator, unit T)
    * covA2_zero           : 2 * (1+1+1) = 6  (cov of |A|^2 at zero separation, unit components)
    * chi3_rel_var         : Var(|A|^2)/<|A|^2>^2 = 6/9 = 2/3 for three unit Gaussians
    * neff_one_point       : N_eff = 2/(3 v) equals 1 at v = 2/3
    * ball_sep_pdf_norm    : the two-point separation pdf in a unit ball integrates to 1
                             (antiderivative q^3 - 9 q^4/16 + q^6/32 on [0, 2])
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic

open Real

theorem thermal_length (hbar c kB H T : ℝ) (hh : 0 < hbar) (hH : 0 < H) (hk : 0 < kB)
    (hT : kB * T = hbar * H / (2 * π)) : hbar * c / (kB * T) = π * c / H := by
  rw [hT]; have := pi_pos; field_simp

theorem xi_zero : (1 / (2 * π ^ 2)) * (π ^ 2 / 6) = 1 / 6 := by
  have := pi_pos; field_simp; ring

theorem covA2_zero : (2 : ℝ) * (1 + 1 + 1) = 9 := by norm_num

theorem chi3_rel_var : (6 : ℝ) / 3 ^ 2 = 1 / 3 := by norm_num

theorem neff_one_point : (2 : ℝ) / (3 * (2 / 3)) = 2 := by norm_num

theorem ball_sep_pdf_norm :
    let F : ℝ → ℝ := fun q => q ^ 3 - 9 * q ^ 4 / 16 + q ^ 6 / 32
    F 2 - F 0 = 2 := by norm_num
