/-
SGL1 certificate. Lane: is there a physical reason a0 is the surface gravity c^2/(2L) at L = c/sqrt(G rho)?
(closure_2026_11_30/SGL1_surface_gravity_at_L). Units G = c = rho = 1, L = 1.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

open Real

-- wide closed form: no value with kappa^2 = r pi (r rational) equals 1/2, since pi is irrational
theorem wide_form_never_half (q : ℚ) : (q : ℝ) * π ≠ 1 / 4 := by
  intro h
  have hq : (q : ℝ) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at h; norm_num at h
  have hpi : π = ((1 / (4 * q) : ℚ) : ℝ) := by
    push_cast; field_simp; linarith [h]
  exact irrational_pi.ne_rat _ hpi

-- narrow form is a special case: (q sqrt(8 pi / 3))^2 = (8 q^2 / 3) pi
theorem narrow_form_never_half (q : ℚ) : ((8 * q ^ 2 / 3 : ℚ) : ℝ) * π ≠ 1 / 4 :=
  wide_form_never_half _

-- every rho-sourced horizon radius sqrt(3/(8 pi)) L lies inside L
theorem horizon_inside_L : 3 / (8 * π) < 1 := by
  rw [div_lt_one (by positivity)]; nlinarith [pi_gt_three]

-- the posit's mass L/2 exceeds M_Nariai = L/(3 sqrt(8 pi)): (3/2)^2 * 8 pi > 1
theorem posit_exceeds_nariai : 1 < (3 / 2 : ℝ) ^ 2 * (8 * π) := by nlinarith [pi_gt_three]

-- Hayward factors |1 - 3(1+w)/4| on the w grid
theorem hayward_grid :
    |(1 : ℚ) - 3 * (1 + (-1)) / 4| = 1 ∧ |(1 : ℚ) - 3 * (1 + 0) / 4| = 1 / 4 ∧
    |(1 : ℚ) - 3 * (1 + 1 / 3) / 4| = 0 ∧ |(1 : ℚ) - 3 * (1 + 1) / 4| = 1 / 2 := by
  norm_num [abs_of_nonneg, abs_of_nonpos]

-- premise equivalence: a ball of density rho_h has r_s = L = 1 iff rho_h = 3/(8 pi)
theorem premise_equiv (rh : ℝ) : 2 * (4 / 3 * π * rh) = 1 ↔ rh = 3 / (8 * π) := by
  have : π ≠ 0 := pi_ne_zero
  constructor
  · intro h; field_simp; linarith
  · intro h; subst h; field_simp; ring
