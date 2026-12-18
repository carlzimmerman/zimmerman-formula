/-
  TWO_ROUTES_KAPPA — K18 Lean certificate that the TVP route and the critical-sphere route
  to kappa = 1/2 are the same algebraic coefficient.

  Lane `deepseek_push/another_kappa_attempt`. Charter FROZEN_CRITERIA_K18.md (committed alone
  before this file and before any K18 script/number).

  TVP route: a_T = c H / (2 pi); 3D Gaussian moment ratio sqrt(3 pi / 8); kappa_PT =
  sqrt(8 pi / 3) / (2 pi); product = 1/2.
  Critical-sphere route (LEAN2 KappaPath): surface gravity of the critical-density sphere at
  the Hubble radius is c H / 2, and the Z footing gives kappa = (4 pi / 3)(3 / (8 pi)) = 1/2.

  The five theorems here prove:
    (1) (1/(2 pi)) * sqrt(3 pi/8) = 1/(2 sqrt(8 pi/3));
    (2) sqrt(3 pi/8) = pi / sqrt(8 pi/3)       [Gaussian ratio = pi / Z];
    (3) (sqrt(8 pi/3)/(2 pi)) * sqrt(3 pi/8) = 1/2;
    (4) (4 pi/3) * (3/(8 pi)) = 1/2;
    (5) the TVP coefficient equals the critical-sphere coefficient.

  Scope: exact algebra of the two conditional routes. It does not remove the one remaining
  physical choice (TVP-T's thermal normalisation vs Unruh matching, equivalently the Z footing
  of the sphere path) and does not derive TVP-1 from frozen v3s. Info only; no gate word moves.
  TVP COMPLETION: kappa = 1/2 DERIVED given TVP-1, TVP-T and the TVP-3 reading; frozen v3s:
  kappa = 1/2 FITTED unchanged; footings never pooled.
-/
import Mathlib.Tactic

open Real

lemma tvp_moment_to_sphere :
    (1 / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8)
      = 1 / (2 * Real.sqrt (8 * Real.pi / 3)) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hL : 0 ≤ (1 / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8) := by positivity
  have hR : 0 ≤ 1 / (2 * Real.sqrt (8 * Real.pi / 3)) := by positivity
  have hl : ((1 / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8)) ^ 2 = 3 / (32 * Real.pi) := by
    rw [mul_pow, div_pow, one_pow, Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 3 * Real.pi / 8)]
    field_simp [hpi.ne']
    ring
  have hr : (1 / (2 * Real.sqrt (8 * Real.pi / 3))) ^ 2 = 3 / (32 * Real.pi) := by
    rw [div_pow, one_pow, mul_pow, Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
    field_simp [hpi.ne']
    ring
  have hsq : ((1 / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8)) ^ 2
      = (1 / (2 * Real.sqrt (8 * Real.pi / 3))) ^ 2 := by rw [hl, hr]
  rw [← Real.sqrt_sq hL, ← Real.sqrt_sq hR, hsq]

lemma gaussian_ratio_eq_pi_over_Z :
    Real.sqrt (3 * Real.pi / 8) = Real.pi / Real.sqrt (8 * Real.pi / 3) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hL : 0 ≤ Real.sqrt (3 * Real.pi / 8) := by positivity
  have hR : 0 ≤ Real.pi / Real.sqrt (8 * Real.pi / 3) := by positivity
  have hl : (Real.sqrt (3 * Real.pi / 8)) ^ 2 = 3 * Real.pi / 8 := by
    rw [Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 3 * Real.pi / 8)]
  have hr : (Real.pi / Real.sqrt (8 * Real.pi / 3)) ^ 2 = 3 * Real.pi / 8 := by
    rw [div_pow, Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
    field_simp [hpi.ne']
  have hsq : (Real.sqrt (3 * Real.pi / 8)) ^ 2
      = (Real.pi / Real.sqrt (8 * Real.pi / 3)) ^ 2 := by rw [hl, hr]
  rw [← Real.sqrt_sq hL, ← Real.sqrt_sq hR, hsq]

lemma tvp_kappa_half :
    (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8) = 1 / 2 := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hL : 0 ≤ (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8) := by positivity
  have hl : ((Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8)) ^ 2
      = 1 / 4 := by
    rw [mul_pow, div_pow, Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3),
      Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 3 * Real.pi / 8)]
    field_simp [hpi.ne']
    ring
  have hsq : ((Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8)) ^ 2
      = (1 / 2 : ℝ) ^ 2 := by
    rw [hl]
    norm_num
  have h2 : (0 : ℝ) ≤ 1 / 2 := by norm_num
  rw [← Real.sqrt_sq hL, ← Real.sqrt_sq h2, hsq]

lemma sphere_kappa_half :
    (4 * Real.pi / 3) * (3 / (8 * Real.pi)) = 1 / 2 := by
  have hpi : Real.pi ≠ 0 := Real.pi_pos.ne'
  field_simp [hpi]
  norm_num

lemma two_routes_kappa_equal :
    (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8)
      = (4 * Real.pi / 3) * (3 / (8 * Real.pi)) := by
  rw [tvp_kappa_half, sphere_kappa_half]

#print axioms tvp_moment_to_sphere
#print axioms gaussian_ratio_eq_pi_over_Z
#print axioms tvp_kappa_half
#print axioms sphere_kappa_half
#print axioms two_routes_kappa_equal
