/-
CL1: Lean certificate for the arithmetic and algebra of the a0_eff (clock) anomaly, and nothing
else. Numbers come from clock_facts.json (SB2/SB4/SB5 record rows, QW11 pinned data_v3.json;
GQS1 Diag 4). Certified: the implied-a0 identity (one SPARC row), the exponential/square-root
identities behind the exponent-1/2 reading, the exact 1/(8 ln 10) value of the half exponent
beta, and numerical inequalities on the quoted slopes and z-values. NOT certified: the physics
(that the anomaly is real, that a0 is a clock quantity, that the fits are right) — those are
data statements. Information only; no gate word; kappa = 1/2, 5.41 and L* FITTED.
-/
import Mathlib

namespace CL1

theorem implied_a0_identity (a0 gbar gobs glaw R y : ℝ) (ha0 : a0 ≠ 0) (hy0 : y ≠ 0)
    (hy : gbar = y * a0) (hR : gobs = R * glaw) (hg : glaw ^ 2 = gbar ^ 2 + a0 * gbar) :
    (gobs ^ 2 - gbar ^ 2) / gbar = a0 * (R ^ 2 * (1 + y) - y) := by
  have hgbar : gbar ≠ 0 := by rw [hy]; exact mul_ne_zero hy0 ha0
  subst hR
  have h1 : (R * glaw) ^ 2 = R ^ 2 * (gbar ^ 2 + a0 * gbar) := by rw [mul_pow, hg]
  rw [h1, hy]
  field_simp
  ring

theorem exp_half_sq (z : ℝ) :
    (Real.exp (z / 2)) ^ 2 = Real.exp z := by
  rw [sq, ← Real.exp_add]
  congr 1
  ring

theorem log_local (a0 z : ℝ) (ha0 : 0 < a0) :
    Real.log (a0 * Real.exp (z / 2)) = Real.log a0 + z / 2 := by
  rw [Real.log_mul (ne_of_gt ha0) (ne_of_gt (Real.exp_pos _)), Real.log_exp]

theorem sqrt_local (z : ℝ) :
    Real.sqrt (Real.exp z) = Real.exp (z / 2) := by rw [← Real.exp_half]

theorem a0_local_density (κ c G ρΛ z : ℝ) (h : 0 ≤ G * ρΛ) :
    κ * c * Real.sqrt (G * (ρΛ * Real.exp z)) =
      κ * c * Real.sqrt (G * ρΛ) * Real.exp (z / 2) := by
  have h2 : G * (ρΛ * Real.exp z) = (G * ρΛ) * Real.exp z := by ring
  rw [h2, Real.sqrt_mul h, ← Real.exp_half]
  ring

theorem four_beta_ln10 :
    (4 : ℝ) * (1 / (8 * Real.log 10)) * Real.log 10 = 1 / 2 := by
  have h : Real.log 10 ≠ 0 := ne_of_gt (Real.log_pos (by norm_num))
  field_simp
  ring

theorem sbeff_slope_over_three :
    (3 : ℝ) * 0.0326 < 0.122 := by norm_num

theorem sbeff_slope_under_four :
    (0.122 : ℝ) < 4 * 0.0326 := by norm_num

theorem sbeff_alt_matches :
    |(0.1215 : ℝ) - 0.122| < 0.001 := by norm_num [abs_lt]

theorem type_slope_below_minus_three :
    (-0.0293 : ℝ) < -3 * 0.0088 := by norm_num

theorem type_slope_abs_under_four :
    -(-0.0293 : ℝ) < 4 * 0.0088 := by norm_num

theorem type_alt_matches :
    |(-0.0292 : ℝ) - -0.0293| < 0.001 := by norm_num [abs_lt]

theorem fg_slope_over_two :
    2 * 0.095 < -(-0.218 : ℝ) := by norm_num

theorem fg_slope_under_three :
    -(-0.218 : ℝ) < 3 * 0.095 := by norm_num

theorem mhil_slope_over_two :
    2 * 0.0403 < -(-0.1073 : ℝ) := by norm_num

theorem lsig_ns :
    |(0.0728 : ℝ)| < 2 * 0.0649 := by norm_num [abs_lt]

theorem gasrich_over_two :
    (2 : ℝ) * 0.0749 < 0.1904 := by norm_num

theorem starich_within_two :
    (0.2692 : ℝ) < 2 * 0.141 := by norm_num

theorem q1_over_two :
    (2 : ℝ) * 0.038 < 0.096 := by norm_num

theorem uma_reverses_ns :
    |(-0.083 : ℝ)| < 2 * 0.059 := by norm_num [abs_lt]

theorem joint_sbeff_ns :
    |(0.1023 : ℝ)| < 2 * 0.0625 := by norm_num [abs_lt]

theorem joint_t_ns :
    |(-0.0062 : ℝ)| < 2 * 0.0166 := by norm_num [abs_lt]

theorem quartiles_monotone :
    (0.665 : ℝ) < 1.031 ∧ (1.031 : ℝ) < 1.053 ∧ (1.053 : ℝ) < 1.19 := by norm_num

theorem zeropoint_near_one :
    |(0.96 : ℝ) - 1| < 0.05 := by norm_num [abs_lt]

theorem intercept_ns :
    |(-0.0175 : ℝ)| < 2 * 0.0248 := by norm_num [abs_lt]

theorem bv_over_one_under_two :
    (0.172 : ℝ) < 0.34 ∧ (0.34 : ℝ) < 2 * 0.172 := by norm_num

theorem bv_no_extra :
    |(-0.059 : ℝ)| < 0.256 := by norm_num [abs_lt]

theorem sb2_beta_over_three :
    (3 : ℝ) * 0.035 < 0.12 := by norm_num

theorem sb2_corr_below_indep :
    (2 : ℝ) * 0.176 < 0.369 := by norm_num

theorem sb2_sigint_near_paper :
    |(0.176 : ℝ) - 0.19| < 0.02 := by norm_num [abs_lt]

theorem gqs1_exponent_half :
    |(0.49984 : ℝ) - 1 / 2| < 0.03417 := by norm_num [abs_lt]

theorem gqs1_beta_implied :
    |(0.0542697 : ℝ) - 0.0542868| < 0.001 := by norm_num [abs_lt]

end CL1

#print axioms CL1.implied_a0_identity
#print axioms CL1.exp_half_sq
#print axioms CL1.log_local
#print axioms CL1.sqrt_local
#print axioms CL1.a0_local_density
#print axioms CL1.four_beta_ln10
#print axioms CL1.sbeff_slope_over_three
#print axioms CL1.sbeff_slope_under_four
#print axioms CL1.sbeff_alt_matches
#print axioms CL1.type_slope_below_minus_three
#print axioms CL1.type_slope_abs_under_four
#print axioms CL1.type_alt_matches
#print axioms CL1.fg_slope_over_two
#print axioms CL1.fg_slope_under_three
#print axioms CL1.mhil_slope_over_two
#print axioms CL1.lsig_ns
#print axioms CL1.gasrich_over_two
#print axioms CL1.starich_within_two
#print axioms CL1.q1_over_two
#print axioms CL1.uma_reverses_ns
#print axioms CL1.joint_sbeff_ns
#print axioms CL1.joint_t_ns
#print axioms CL1.quartiles_monotone
#print axioms CL1.zeropoint_near_one
#print axioms CL1.intercept_ns
#print axioms CL1.bv_over_one_under_two
#print axioms CL1.bv_no_extra
#print axioms CL1.sb2_beta_over_three
#print axioms CL1.sb2_corr_below_indep
#print axioms CL1.sb2_sigint_near_paper
#print axioms CL1.gqs1_exponent_half
#print axioms CL1.gqs1_beta_implied
