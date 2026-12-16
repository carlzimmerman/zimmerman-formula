/-
  K6 CLOSURE_KAPPA — Lean certificate: the moment-dictionary alternatives are exactly different
  numbers, and none of them equals 1/2.

  Lane `deepseek_push/another_kappa_attempt`, FROZEN_CRITERIA_K6.md (1a57f16946).
  Information only: adopts nothing, changes no gate word; kappa = 1/2, 5.41 and L* remain
  FITTED in the frozen v3s action; footings are never pooled.

  For the standard 3D Gaussian (per-component sigma, component variance sigma^2):
    mean magnitude  m = sqrt(8/pi) sigma,   rms r = sqrt 3 sigma,   mode = sqrt 2 sigma.
  With a_T = the reference homogeneous degree-1 statistic and a0 = rms, kappa is
    a_T = mean      -> 1/2            (the K5 TVP dictionary; maxwell_landing)
    a_T = rms       -> sqrt(2/(3pi))  = 0.460659  (P-T)
    a_T = mode      -> 1/sqrt(pi)     = 0.564190
    a_T = component -> sqrt(2/pi)     = 0.797885
    a_T = rms, a0 = mean -> 4/(3pi)   = 0.424413  (swapped)
  This file certifies that the last three alternatives are not 1/2: equality would force
  pi = 8/3, 4 or 8, contradicting `irrational_pi`.  The main landing is certified in
  AnotherKappa (`maxwell_landing`).

  NOT formalised here: the (d,p) classification table over Gamma functions (script C1), the
  monodromy/Euler/Cardy mechanism audit (script C4-C6), and the dictionary irreducibility
  (a scaling argument, script C3).
-/
import AnotherKappa
import Mathlib.Analysis.Real.Pi.Irrational
import Mathlib.Tactic

open Real

/-- The swapped dictionary (a_T = rms, a0 = mean) gives kappa = 4/(3 pi) != 1/2;
equality would force pi = 8/3. -/
theorem kappa_swapped_ne_half : (4 : ℝ) / (3 * Real.pi) ≠ 1 / 2 := by
  intro h
  have hp : Real.pi = 8 / 3 := by
    field_simp [Real.pi_ne_zero] at h
    linarith
  exact irrational_pi ⟨(8 : ℚ) / 3, by
    rw [Rat.cast_div, Rat.cast_ofNat]
    linarith⟩

/-- The mode-time dictionary gives kappa = 1/sqrt(pi) != 1/2; equality would force pi = 4. -/
theorem kappa_mode_ne_half : (1 : ℝ) / Real.sqrt Real.pi ≠ 1 / 2 := by
  intro h
  have hsqrt : Real.sqrt Real.pi = 2 := by
    have hpi : (0 : ℝ) < Real.sqrt Real.pi := Real.sqrt_pos.mpr Real.pi_pos
    field_simp [hpi.ne'] at h
    linarith
  have hsq : Real.pi = 4 := by
    have := congrArg (fun x : ℝ => x ^ 2) hsqrt
    rw [Real.sq_sqrt Real.pi_pos.le] at this
    norm_num at this
  exact irrational_pi ⟨(4 : ℚ), by
    rw [Rat.cast_ofNat]
    linarith⟩

/-- The per-component-time dictionary gives kappa = sqrt(2/pi) != 1/2; equality would force
pi = 8. -/
theorem kappa_component_ne_half : Real.sqrt (2 / Real.pi) ≠ 1 / 2 := by
  intro h
  have hsq : 2 / Real.pi = 1 / 4 := by
    have := congrArg (fun x : ℝ => x ^ 2) h
    rw [Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 2 / Real.pi)] at this
    norm_num at this
    exact this
  have hp : Real.pi = 8 := by
    field_simp [Real.pi_ne_zero] at hsq
    linarith
  exact irrational_pi ⟨(8 : ℚ), by
    rw [Rat.cast_ofNat]
    linarith⟩

#print axioms kappa_swapped_ne_half
#print axioms kappa_mode_ne_half
#print axioms kappa_component_ne_half
