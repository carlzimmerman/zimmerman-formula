/-
  TTH1 — thermal-time clock certificate (closure_2026_12_18/TTH1_thermal_time_clock). Algebra only.
  Bisognano-Wichmann normalisation: rapidity = 2 pi * (modular parameter s), so for an observer whose
  rapidity advances at rate k / (c * xi) per proper time, ds/dtau = k / (2 pi c xi).
  Thermal time hypothesis: T = (hbar/k_B) ds/dtau.  Proposal: a_T = c ds/dtau.
    * modular_unruh       : Rindler (k = a, xi = 1)    -> T = hbar a / (2 pi c k_B)
    * modular_gh          : dS origin (k = cH, xi = 1) -> T = hbar H / (2 pi k_B)
    * modular_tolman      : dS radius (xi > 0)          -> T = hbar H / (2 pi k_B xi)
    * thermal_clock_alpha : a_T = c ds/dtau = alpha cH/(2 pi) forces alpha = 1
    * rapidity_clock_alpha: the rapidity rate (no 2 pi) gives alpha = 2 pi
    * thermal_clock_kappa : with a0 = a_T sqrt(3 pi/8) and H^2 = 8 pi G rho/3, a0 = (1/2) c sqrt(G rho)
-/
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

open Real

noncomputable def dsdtau (k c xi : ℝ) : ℝ := k / (2 * π * c * xi)

theorem modular_unruh (hb kB a c : ℝ) (hc : c ≠ 0) (hk : kB ≠ 0) :
    hb / kB * dsdtau a c 1 = hb * a / (2 * π * c * kB) := by
  unfold dsdtau; have := pi_pos; field_simp

theorem modular_gh (hb kB H c : ℝ) (hc : c ≠ 0) (hk : kB ≠ 0) :
    hb / kB * dsdtau (c * H) c 1 = hb * H / (2 * π * kB) := by
  unfold dsdtau; have := pi_pos; field_simp

theorem modular_tolman (hb kB H c xi : ℝ) (hc : c ≠ 0) (hk : kB ≠ 0) (hxi : xi ≠ 0) :
    hb / kB * dsdtau (c * H) c xi = hb * H / (2 * π * kB * xi) := by
  unfold dsdtau; have := pi_pos; field_simp

theorem thermal_clock_alpha (c H alpha : ℝ) (hc : 0 < c) (hH : 0 < H)
    (h : c * dsdtau (c * H) c 1 = alpha * c * H / (2 * π)) : alpha = 1 := by
  unfold dsdtau at h
  have hpi := pi_pos
  have hcH : c * H ≠ 0 := by positivity
  field_simp at h
  nlinarith [mul_pos hc hH, mul_pos (mul_pos hc hH) hpi]

theorem rapidity_clock_alpha (c H alpha : ℝ) (hc : 0 < c) (hH : 0 < H)
    (h : c * ((c * H) / (c * 1)) = alpha * c * H / (2 * π)) : alpha = 2 * π := by
  have hpi := pi_pos
  field_simp at h
  nlinarith [mul_pos hc hH, mul_pos (mul_pos hc hH) hpi]

theorem thermal_clock_kappa (c G rho : ℝ) (hc : 0 < c) (hG : 0 < G) (hr : 0 < rho) :
    c * dsdtau (c * sqrt (8 * π * G * rho / 3)) c 1 * sqrt (3 * π / 8) = (1 / 2) * c * sqrt (G * rho) := by
  unfold dsdtau
  have hpi := pi_pos
  have h1 : sqrt (8 * π * G * rho / 3) * sqrt (3 * π / 8) = π * sqrt (G * rho) := by
    rw [← sqrt_mul (by positivity)]
    have : 8 * π * G * rho / 3 * (3 * π / 8) = π ^ 2 * (G * rho) := by ring
    rw [this, sqrt_mul (by positivity), sqrt_sq hpi.le]
  have hc' : c ≠ 0 := hc.ne'
  field_simp
  rw [show π * 3 / 8 = 3 * π / 8 by ring]
  exact h1
