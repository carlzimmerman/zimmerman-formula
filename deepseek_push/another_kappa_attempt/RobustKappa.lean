/-
  K8 ROBUST_KAPPA — Lean certificate for the TVP robustness audit.

  Lane `deepseek_push/another_kappa_attempt`, FROZEN_CRITERIA_K8.md (a59dc75878).
  Information only relative to frozen v3s: TVP COMPLETION kappa=1/2 DERIVED (unchanged);
  v3s kappa=1/2 FITTED (unchanged); no v3s gate word moves; footings never pooled.

  Theorems:
    kappa_alpha        : a_T = alpha * kappa_PT * c sqrt(G rho), a0 = a_T sqrt(3 pi/8)
                         -> a0 = (alpha/2) * c sqrt(G rho).  (alpha = temperature convention)
    kappa_alpha_half_iff : (alpha/2 = 1/2) <-> alpha = 1.
    kappa_d1_ne_half   : the d=1 Gaussian (half-normal) value 1/sqrt 3 is not 1/2.
  The main alpha=1 landing is `kappa_dictionary_landing` (DictionaryKappa).
-/
import DictionaryKappa
import Mathlib.Analysis.Real.Pi.Irrational
import Mathlib.Tactic

open Real

/-- Temperature-convention scaling: if a_T = alpha * (kappa_PT c sqrt(G rho)) and
a0 = a_T sqrt(3 pi/8), then a0 = (alpha/2) c sqrt(G rho). -/
theorem kappa_alpha (aT a0 c G rho alpha : ℝ)
    (hT : aT = alpha * (c * Real.sqrt (G * rho) * (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi))))
    (hr : a0 = aT * Real.sqrt (3 * Real.pi / 8)) :
    a0 = (alpha / 2) * (c * Real.sqrt (G * rho)) := by
  rw [hr, hT]
  calc
    alpha * (c * Real.sqrt (G * rho) * (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi))) *
        Real.sqrt (3 * Real.pi / 8)
        = alpha * (c * Real.sqrt (G * rho) *
            ((Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi)) * Real.sqrt (3 * Real.pi / 8))) := by
          ring
    _ = alpha * (c * Real.sqrt (G * rho) * (1 / 2)) := by rw [maxwell_landing]
    _ = (alpha / 2) * (c * Real.sqrt (G * rho)) := by ring

/-- kappa = alpha/2 is 1/2 if and only if alpha = 1. -/
theorem kappa_alpha_half_iff (alpha : ℝ) : alpha / 2 = 1 / 2 ↔ alpha = 1 := by
  constructor <;> intro h <;> linarith

/-- The d = 1 Gaussian (half-normal) value is 1/sqrt 3, not 1/2. -/
theorem kappa_d1_ne_half : (1 : ℝ) / Real.sqrt 3 ≠ 1 / 2 := by
  intro h
  have hsqrt : Real.sqrt 3 = 2 := by
    have h3 : (0 : ℝ) < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
    field_simp [h3.ne'] at h
    linarith
  have hsq : (3 : ℝ) = 4 := by
    have := congrArg (fun x : ℝ => x ^ 2) hsqrt
    rw [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)] at this
    norm_num at this
  norm_num at hsq

#print axioms kappa_alpha
#print axioms kappa_alpha_half_iff
#print axioms kappa_d1_ne_half
