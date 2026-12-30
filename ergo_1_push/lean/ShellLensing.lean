import Mathlib

/-!
# Thin-shell lensing identities

The projected surface density of a thin spherical shell is used as the standard
geometric input

  Sigma(R) = M / (2 pi a sqrt(a^2-R^2)),  0 <= R < a.

The factor is also checked algebraically from the two line-of-sight intersections
with surface density `M/(4 pi a^2)`. This file then derives the exact enclosed
projected mass and mean surface density by an interval integral. It does not claim
that a real lens has been detected or that the shell is a covariant solution.
-/

namespace ErgoGravity

open MeasureTheory intervalIntegral

/-- Projected surface density of a thin spherical shell of mass `M`, radius `a`. -/
noncomputable def shellSigma (M a R : ℝ) : ℝ :=
  M / (2 * Real.pi * a * Real.sqrt (a ^ 2 - R ^ 2))

/-- Enclosed projected mass inside `R`, for `0 <= R < a`. -/
noncomputable def shellEnclosedMass (M a R : ℝ) : ℝ :=
  M * (1 - Real.sqrt (a ^ 2 - R ^ 2) / a)

/-- Mean surface density inside `R`; convergence requires a separate `Sigma_crit`. -/
noncomputable def shellMeanSurfaceDensity (M a R : ℝ) : ℝ :=
  shellEnclosedMass M a R / (Real.pi * R ^ 2)

/-- The two line-of-sight intersections give the projection factor. -/
theorem shellSigma_from_surface_density {M a R : ℝ}
    (ha : 0 < a) (hR : 0 ≤ R) (hRa : R < a) :
    2 * (M / (4 * Real.pi * a ^ 2)) * (a / Real.sqrt (a ^ 2 - R ^ 2)) =
      shellSigma M a R := by
  have hsq : 0 < a ^ 2 - R ^ 2 := by nlinarith
  have hs : 0 < Real.sqrt (a ^ 2 - R ^ 2) := Real.sqrt_pos.2 hsq
  unfold shellSigma
  field_simp [ha.ne', hs.ne', Real.pi_pos.ne']
  <;> ring

/-- Central projected density is the sum of the two layers. -/
theorem shellSigma_center {M a : ℝ} (ha : 0 < a) :
    shellSigma M a 0 = M / (2 * Real.pi * a ^ 2) := by
  unfold shellSigma
  have hsq : Real.sqrt (a ^ 2 - 0 ^ 2) = a := by
    rw [show a ^ 2 - 0 ^ 2 = a ^ 2 by ring, Real.sqrt_sq ha.le]
  rw [hsq]
  ring

/-- Enclosed projected mass starts at zero. -/
theorem shellEnclosedMass_zero {M a : ℝ} (ha : 0 < a) :
    shellEnclosedMass M a 0 = 0 := by
  unfold shellEnclosedMass
  have hsq : Real.sqrt (a ^ 2 - 0 ^ 2) = a := by
    rw [show a ^ 2 - 0 ^ 2 = a ^ 2 by ring, Real.sqrt_sq ha.le]
  rw [hsq, div_self ha.ne', sub_self, mul_zero]

/-- Derivative of the enclosed projected mass, away from the shell edge. -/
theorem hasDerivAt_shellEnclosedMass {M a r : ℝ}
    (ha : 0 < a) (hr : 0 ≤ r) (hra : r < a) :
    HasDerivAt (fun R : ℝ => shellEnclosedMass M a R)
      (M * r / (a * Real.sqrt (a ^ 2 - r ^ 2))) r := by
  have hsq : 0 < a ^ 2 - r ^ 2 := by nlinarith
  have hs : 0 < Real.sqrt (a ^ 2 - r ^ 2) := Real.sqrt_pos.2 hsq
  have hinner : HasDerivAt (fun R : ℝ => a ^ 2 - R ^ 2) (-2 * r) r := by
    convert (hasDerivAt_const r (a ^ 2)).sub ((hasDerivAt_id r).pow 2) using 1 <;> try rfl
    simp
  have hsqrt : HasDerivAt (fun R : ℝ => Real.sqrt (a ^ 2 - R ^ 2))
      (-2 * r / (2 * Real.sqrt (a ^ 2 - r ^ 2))) r := hinner.sqrt hsq.ne'
  have h' : HasDerivAt
      (fun R : ℝ => M - (M / a) * Real.sqrt (a ^ 2 - R ^ 2))
      (0 - (M / a) * (-2 * r / (2 * Real.sqrt (a ^ 2 - r ^ 2)))) r :=
    (hasDerivAt_const r M).sub (hsqrt.const_mul (M / a))
  convert h' using 1
  · ext R
    unfold shellEnclosedMass
    ring
  · field_simp [ha.ne', hs.ne'] <;> ring

/-- Exact enclosed projected mass from the shell profile. -/
theorem integral_shellSigma {M a R : ℝ}
    (ha : 0 < a) (hR : 0 ≤ R) (hRa : R < a) :
    ∫ r in (0 : ℝ)..R, shellSigma M a r * (2 * Real.pi * r) =
      shellEnclosedMass M a R := by
  have hderiv : ∀ r ∈ Set.uIcc (0 : ℝ) R,
      HasDerivAt (fun x : ℝ => shellEnclosedMass M a x)
        (shellSigma M a r * (2 * Real.pi * r)) r := by
    intro r hr
    rw [Set.uIcc_of_le hR] at hr
    have hr0 : 0 ≤ r := hr.1
    have hrR : r ≤ R := hr.2
    have hra : r < a := lt_of_le_of_lt hrR hRa
    have h := hasDerivAt_shellEnclosedMass (M := M) ha hr0 hra
    have hsq : 0 < a ^ 2 - r ^ 2 := by nlinarith
    have hs : 0 < Real.sqrt (a ^ 2 - r ^ 2) := Real.sqrt_pos.2 hsq
    convert h using 1
    unfold shellSigma
    field_simp [ha.ne', hs.ne', Real.pi_pos.ne']
    <;> ring
  have hcont : ContinuousOn
      (fun r : ℝ => shellSigma M a r * (2 * Real.pi * r)) (Set.uIcc (0 : ℝ) R) := by
    rw [Set.uIcc_of_le hR]
    intro r hr
    have hr0 : 0 ≤ r := hr.1
    have hrR : r ≤ R := hr.2
    have hra : r < a := lt_of_le_of_lt hrR hRa
    have hsq : 0 < a ^ 2 - r ^ 2 := by nlinarith
    have hs : Real.sqrt (a ^ 2 - r ^ 2) ≠ 0 := (Real.sqrt_pos.2 hsq).ne'
    unfold shellSigma
    apply ContinuousWithinAt.mul
    · apply ContinuousWithinAt.div continuousWithinAt_const
      · fun_prop
      · exact mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) Real.pi_pos.ne') ha.ne') hs
    · fun_prop
  have hint : IntervalIntegrable
      (fun r : ℝ => shellSigma M a r * (2 * Real.pi * r)) volume 0 R :=
    hcont.intervalIntegrable
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f := fun x : ℝ => shellEnclosedMass M a x)
    (f' := fun r : ℝ => shellSigma M a r * (2 * Real.pi * r))
    hderiv hint
  rw [h, shellEnclosedMass_zero ha, sub_zero]

/-- Mean surface density inside `R`, written explicitly. -/
theorem shellMeanSurfaceDensity_formula {M a R : ℝ}
    (ha : 0 < a) (hR : 0 < R) (hRa : R < a) :
    shellMeanSurfaceDensity M a R =
      M * (1 - Real.sqrt (a ^ 2 - R ^ 2) / a) / (Real.pi * R ^ 2) := by
  unfold shellMeanSurfaceDensity shellEnclosedMass
  have hsq : 0 < a ^ 2 - R ^ 2 := by nlinarith
  have hs : 0 < Real.sqrt (a ^ 2 - R ^ 2) := Real.sqrt_pos.2 hsq
  field_simp [ha.ne', hR.ne', Real.pi_pos.ne']

end ErgoGravity

#print axioms ErgoGravity.shellSigma_from_surface_density
#print axioms ErgoGravity.shellSigma_center
#print axioms ErgoGravity.shellEnclosedMass_zero
#print axioms ErgoGravity.hasDerivAt_shellEnclosedMass
#print axioms ErgoGravity.integral_shellSigma
#print axioms ErgoGravity.shellMeanSurfaceDensity_formula