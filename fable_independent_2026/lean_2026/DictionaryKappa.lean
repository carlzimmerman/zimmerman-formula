/-
  K7 DICTIONARY_KAPPA — Lean certificate for the TVP dictionary derivation (response degrees).

  Lane `deepseek_push/another_kappa_attempt`, FROZEN_CRITERIA_K7.md (f065899e90).
  Owner direction 2026-12-16: TVP completion adopted; kappa = 1/2 DERIVED there.
  The frozen v3s action is untouched: kappa = 1/2 FITTED in v3s; footings never pooled.

  Content:
    kappa_dictionary_landing : if the thermal scale a_T = kappa_PT * c * sqrt(G rho)
      (kappa_PT = sqrt(8 pi/3)/(2 pi) = 0.460659, Unruh-linear first moment) and
      a0 = a_T * sqrt(3 pi/8) (rms/mean ratio of the 3D Gaussian, second moment), then
      a0 = (1/2) * c * sqrt(G rho) exactly.
    kappa_PT_ne_half : kappa_PT != 1/2 (equality forces pi = 8/3).
    degree_selection_only_one_two : among the degree assignments with q_T, q_v in {1,2},
      the two degenerate/one-degree alternatives kappa_PT = sqrt(2/(3pi)) and
      kappa_(2,1) = 4/(3pi) are both != 1/2, so only (q_T, q_v) = (1, 2) hits 1/2
      (the (1,2) landing is kappa_dictionary_landing / maxwell_landing).

  NOT formalised here: the physical reading of the Unruh and vacuum relation degrees
  (script D5), and the K5 Gibbs/max-entropy theorems (ThermalKappa.lean).
-/
import AnotherKappa
import ClosureKappa
import Mathlib.Analysis.Real.Pi.Irrational
import Mathlib.Tactic

open Real

/-- kappa_PT = sqrt(8 pi/3)/(2 pi) != 1/2; equality would force pi = 8/3. -/
theorem kappa_PT_ne_half : Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) ≠ 1 / 2 := by
  intro h
  have hsq : 8 * Real.pi / 3 = Real.pi ^ 2 := by
    have hroot : Real.sqrt (8 * Real.pi / 3) = Real.pi := by
      have h2pi : (2 * Real.pi) ≠ 0 := by positivity
      field_simp [h2pi] at h
      linarith
    have := congrArg (fun x : ℝ => x ^ 2) hroot
    rw [Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)] at this
    exact this
  have hfac : Real.pi * (8 / 3 - Real.pi) = 0 := by nlinarith [hsq]
  have hpi : Real.pi = 8 / 3 := by
    have := (mul_eq_zero.mp hfac).resolve_left Real.pi_ne_zero
    linarith
  exact irrational_pi ⟨(8 : ℚ) / 3, by
    rw [Rat.cast_div, Rat.cast_ofNat]
    linarith⟩

/-- The TVP dictionary landing: a_T = kappa_PT c sqrt(G rho), a0 = a_T sqrt(3 pi/8) gives
a0 = (1/2) c sqrt(G rho) exactly. -/
theorem kappa_dictionary_landing (aT a0 c G rho : ℝ)
    (hT : aT = c * Real.sqrt (G * rho) * (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)))
    (hr : a0 = aT * Real.sqrt (3 * Real.pi / 8)) :
    a0 = (1 / 2) * c * Real.sqrt (G * rho) := by
  rw [hr, hT]
  calc
    c * Real.sqrt (G * rho) * (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) *
        Real.sqrt (3 * Real.pi / 8)
        = c * Real.sqrt (G * rho) *
            ((Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8)) := by
          ring
    _ = c * Real.sqrt (G * rho) * (1 / 2) := by rw [maxwell_landing]
    _ = (1 / 2) * c * Real.sqrt (G * rho) := by ring

/-- Degree-selection: the (1,1)/(2,2) value kappa_PT and the (2,1) value 4/(3 pi) are both
not 1/2; hence among {1,2}^2 only (q_T,q_v)=(1,2) hits 1/2. -/
theorem degree_selection_only_one_two :
    (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) ≠ 1 / 2) ∧
      ((4 : ℝ) / (3 * Real.pi) ≠ 1 / 2) := by
  exact ⟨kappa_PT_ne_half, kappa_swapped_ne_half⟩

#print axioms kappa_PT_ne_half
#print axioms kappa_dictionary_landing
#print axioms degree_selection_only_one_two
