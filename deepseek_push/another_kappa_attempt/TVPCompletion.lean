/-
  TVP_COMPLETION — integrated Lean certificate for the TVP derivation chain.

  Lane `deepseek_push/another_kappa_attempt`. Charter FROZEN_CRITERIA_K14.md (committed alone
  before this library).

  This library packages the full conditional derivation of a0 = 1/2 c sqrt(G rho) with explicit
  hypotheses:
    hFriedmann : H_Lambda = sqrt(8 pi G rho / 3)          (standard GR Friedmann/de Sitter)
    hTVPT      : a_T = c H_Lambda / (2 pi)                (TVP-T normalisation, alpha = 1)
    hTVP3      : a0 = a_T * (sqrt 3 / sqrt(8 / pi))       (TVP-3 dictionary reading; sqrt 3 and
                                                           sqrt(8/pi) are the Gaussian rms, mean)
  The proof rewrites sqrt 3 / sqrt(8/pi) to sqrt(3 pi/8) with `gauss_rms_over_mean` (AnotherKappa),
  so the dependency on the Gaussian moments is real in Lean, and then uses the exact timing
  identity `thermal_kappa` (ThermalKappa).

  What is NOT proved here: the physical measure selecting TVP-1, the physical reading TVP-3,
  and the normalisation TVP-T; these are explicit named hypotheses. Frozen v3s is untouched:
  TVP COMPLETION kappa = 1/2 DERIVED given TVP-1, TVP-T and TVP-3; frozen v3s kappa = 1/2
  FITTED unchanged; no gate word moves; footings never pooled.
-/
import ThermalKappa
import DictionaryKappa
import AnotherKappa
import Mathlib.Tactic

open Real

/-- The Gaussian moment ratio M2/M1 = sqrt(3 pi / 8) (TVP-1 + TVP-2 output). -/
noncomputable def tvpMomentRatio : ℝ := Real.sqrt (3 * Real.pi / 8)

/-- The full conditional TVP landing with explicit Friedmann, TVP-T and TVP-3 hypotheses. -/
theorem tvp_completion_landing (a0 aT H c G rho : ℝ)
    (hG : 0 < G) (hrho : 0 < rho)
    (hFriedmann : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (hTVPT : aT = c * H / (2 * Real.pi))
    (hTVP3 : a0 = aT * (Real.sqrt 3 / Real.sqrt (8 / Real.pi))) :
    a0 = (1 / 2) * c * Real.sqrt (G * rho) := by
  rw [hTVP3, hTVPT, hFriedmann, gauss_rms_over_mean]
  have hmain := ThermalKappa.thermal_kappa c G rho hG hrho
  rw [hmain]
  ring

/-- The same landing read as kappa = a0/(c sqrt(G rho)) = 1/2. -/
theorem tvp_completion_kappa_half (a0 aT H c G rho : ℝ)
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho)
    (hFriedmann : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (hTVPT : aT = c * H / (2 * Real.pi))
    (hTVP3 : a0 = aT * (Real.sqrt 3 / Real.sqrt (8 / Real.pi))) :
    a0 / (c * Real.sqrt (G * rho)) = 1 / 2 := by
  have h := tvp_completion_landing a0 aT H c G rho hG hrho hFriedmann hTVPT hTVP3
  have hGr : 0 < Real.sqrt (G * rho) := Real.sqrt_pos.mpr (mul_pos hG hrho)
  have hcG : c * Real.sqrt (G * rho) ≠ 0 := (mul_pos hc hGr).ne'
  rw [h]
  field_simp [hcG]

/-- General temperature convention alpha: a_T = alpha c H/(2 pi) gives a0 = (alpha/2)c sqrt(G rho). -/
theorem tvp_completion_alpha (a0 aT H c G rho alpha : ℝ)
    (hG : 0 < G) (hrho : 0 < rho)
    (hFriedmann : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (hTVPT : aT = alpha * (c * H / (2 * Real.pi)))
    (hTVP3 : a0 = aT * (Real.sqrt 3 / Real.sqrt (8 / Real.pi))) :
    a0 = (alpha / 2) * c * Real.sqrt (G * rho) := by
  rw [hTVP3, hTVPT, hFriedmann, gauss_rms_over_mean]
  have hmain := ThermalKappa.thermal_kappa c G rho hG hrho
  calc
    alpha * (c * Real.sqrt (8 * Real.pi * G * rho / 3) / (2 * Real.pi)) *
        Real.sqrt (3 * Real.pi / 8)
        = alpha * ((c * Real.sqrt (8 * Real.pi * G * rho / 3) / (2 * Real.pi)) *
            Real.sqrt (3 * Real.pi / 8)) := by ring
    _ = alpha * (c * Real.sqrt (G * rho) / 2) := by rw [hmain]
    _ = (alpha / 2) * c * Real.sqrt (G * rho) := by ring

/-- kappa = alpha/2 equals 1/2 iff alpha = 1. -/
theorem tvp_completion_alpha_half_iff (alpha : ℝ) :
    alpha / 2 = 1 / 2 ↔ alpha = 1 := by
  constructor <;> intro h <;> linarith

#print axioms tvp_completion_landing
#print axioms tvp_completion_kappa_half
#print axioms tvp_completion_alpha
#print axioms tvp_completion_alpha_half_iff
