/-
DIP1 false twin: three false claims, each with the tactic that proves its true counterpart in DipoleBound.lean.
The build must fail on exactly these three and on nothing else.

Build: (cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_20/DIP1_dipole_radiation_sensitivities/DipoleBound_MUTATE.lean)
-/
import Mathlib

namespace DIP1Mutate

def frac (c x d : ℝ) : ℝ := c * d ^ 2 * x

/-- True control (must compile): the fraction vanishes at equal sensitivities. -/
theorem frac_zero (c x : ℝ) : frac c x 0 = 0 := by
  simp [frac]

/-- FALSE 1: the difference of two sensitivities is bounded by the difference of their bounds. -/
theorem dsigma_bound_false (sA sB SA SB : ℝ) (hA : |sA| ≤ SA) (hB : |sB| ≤ SB) : |sA - sB| ≤ SA - SB := by
  rw [abs_le] at hA hB ⊢
  constructor <;> linarith [hA.1, hA.2, hB.1, hB.2]

/-- FALSE 2: the published target with the wrong factor (P_dip/Ω = C instead of (3/2) C). -/
theorem target_false (dσ C v q : ℝ) (hq : q = C) :
    (5 / 48) * dσ ^ 2 * q / v ^ 2 = (5 / 32) * dσ ^ 2 * C / v ^ 2 := by
  subst hq
  ring

/-- FALSE 3: the strong-equivalence pass without premise P-K (the khronon sensitivity left free). -/
theorem conditional_sep_false (σK σP S B : ℝ) (LO : |σP| ≤ S) (hb : S < B) : |σK + σP| < B := by
  rw [zero_add]
  exact lt_of_le_of_lt LO hb

end DIP1Mutate
