import ShellLensing

/-!
Deliberately false twins of the shell-normalization identities. This file MUST NOT compile.
-/

namespace ErgoGravity

/-- False: this is the dimensionally wrong profile missing `1/a`. -/
theorem mutant_shellSigma_missing_a {M a R : ℝ}
    (ha : 0 < a) (hR : 0 ≤ R) (hRa : R < a) :
    shellSigma M a R = M / (2 * Real.pi * Real.sqrt (a ^ 2 - R ^ 2)) := by
  have hsq : 0 < a ^ 2 - R ^ 2 := by nlinarith
  have hs : 0 < Real.sqrt (a ^ 2 - R ^ 2) := Real.sqrt_pos.2 hsq
  unfold shellSigma
  field_simp [ha.ne', hs.ne', Real.pi_pos.ne']
  <;> ring

/-- False: the enclosed mass is not obtained by omitting the division by `a`. -/
theorem mutant_enclosed_mass_no_divide {M a R : ℝ} :
    shellEnclosedMass M a R = M * (1 - Real.sqrt (a ^ 2 - R ^ 2)) := by
  unfold shellEnclosedMass
  ring

end ErgoGravity
