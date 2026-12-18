/-
  KAPPA_FAMILY — KR22 parametric Lean certificate for the one-parameter kappa family.

  Lane `closure_2026_12_18/KR22_kappa_family_lean`. Charter FROZEN_CRITERIA.md committed alone
  before this file/script/number.

  Given H^2 = 8*pi*G*rho/3 and a_T = alpha * c * H / (2*pi):
    kappa_alpha_family : if a0 = a_T * sqrt(3*pi/8) and kappa = a0/(c*sqrt(G*rho)),
                         then kappa = alpha/2.
    alpha_half_iff     : alpha/2 = 1/2 iff alpha = 1.
    unruh_kappa_pi     : alpha = 2*pi gives kappa = pi.
  Critical-sphere footing a0 = (cH/2)/f:
    sphere_kappa_footing : kappa = Zk/(2*f), Zk = sqrt(8*pi/3).
    sphere_own_kappa     : f = 1 gives kappa = Zk/2 = 1.4472...
    sphere_own_kappa_ne_half : Zk/2 != 1/2.
    tvp_sphere_match_iff : alpha/2 = Zk/(2*f) iff f = Zk/alpha.

  Info only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
-/
import Mathlib.Tactic
import Mathlib.Analysis.Real.Pi.Bounds
open Real

noncomputable def Zk : ℝ := Real.sqrt (8 * Real.pi / 3)

lemma sqrt_H (G rho : ℝ) :
    Real.sqrt (8 * Real.pi * G * rho / 3) = Zk * Real.sqrt (G * rho) := by
  unfold Zk
  rw [show 8 * Real.pi * G * rho / 3 = (8 * Real.pi / 3) * (G * rho) by ring]
  rw [Real.sqrt_mul (by positivity)]

lemma sqrt_gaussian_product :
    Real.sqrt (8 * Real.pi / 3) * Real.sqrt (3 * Real.pi / 8) = Real.pi := by
  rw [← Real.sqrt_mul (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
  rw [show (8 * Real.pi / 3) * (3 * Real.pi / 8) = Real.pi ^ 2 by ring]
  rw [Real.sqrt_sq (by positivity : (0 : ℝ) ≤ Real.pi)]

theorem kappa_alpha_family
    (G rho c H alpha aT a0 kappa : ℝ)
    (hG : 0 < G) (hrho : 0 < rho) (hc : 0 < c)
    (hH : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (hTVPT : aT = alpha * c * H / (2 * Real.pi))
    (hGauss : a0 = aT * Real.sqrt (3 * Real.pi / 8))
    (hkappa : kappa = a0 / (c * Real.sqrt (G * rho))) :
    kappa = alpha / 2 := by
  have hZ := sqrt_H G rho
  have hprod := sqrt_gaussian_product
  have hZ' : Real.sqrt (8 * Real.pi * G * rho / 3) = Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho) := by
    simpa [Zk] using hZ
  have hH' : H = Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho) := by rw [hH, hZ']
  have hsqrtG : 0 < Real.sqrt (G * rho) := Real.sqrt_pos.mpr (by positivity)
  have hpi : 0 < Real.pi := Real.pi_pos
  rw [hkappa, hGauss, hTVPT, hH']
  have hnum : (alpha * c * (Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho)) / (2 * Real.pi))
        * Real.sqrt (3 * Real.pi / 8)
      = alpha * c * Real.sqrt (G * rho) / 2 := by
    calc
      (alpha * c * (Real.sqrt (8 * Real.pi / 3) * Real.sqrt (G * rho)) / (2 * Real.pi))
          * Real.sqrt (3 * Real.pi / 8)
          = alpha * c * Real.sqrt (G * rho)
              * (Real.sqrt (8 * Real.pi / 3) * Real.sqrt (3 * Real.pi / 8)) / (2 * Real.pi) := by ring
      _ = alpha * c * Real.sqrt (G * rho) * Real.pi / (2 * Real.pi) := by rw [hprod]
      _ = alpha * c * Real.sqrt (G * rho) / 2 := by field_simp [hpi.ne']
  rw [hnum]
  field_simp [hc.ne', hsqrtG.ne']

theorem alpha_half_iff (alpha : ℝ) : alpha / 2 = 1 / 2 ↔ alpha = 1 := by
  constructor <;> intro h <;> linarith

theorem unruh_kappa_pi : (2 * Real.pi) / 2 = Real.pi := by ring

theorem sphere_kappa_footing
    (G rho c H f kappa : ℝ)
    (hG : 0 < G) (hrho : 0 < rho) (hc : 0 < c) (hf : 0 < f)
    (hH : H = Real.sqrt (8 * Real.pi * G * rho / 3))
    (hkappa : kappa = (c * H / (2 * f)) / (c * Real.sqrt (G * rho))) :
    kappa = Zk / (2 * f) := by
  have hZ := sqrt_H G rho
  have hsqrtG : 0 < Real.sqrt (G * rho) := Real.sqrt_pos.mpr (by positivity)
  have hpi : 0 < Real.pi := Real.pi_pos
  rw [hkappa, hH, hZ]
  field_simp [hc.ne', hf.ne', hsqrtG.ne']

theorem sphere_own_kappa
    (G rho c H : ℝ)
    (hG : 0 < G) (hrho : 0 < rho) (hc : 0 < c)
    (hH : H = Real.sqrt (8 * Real.pi * G * rho / 3)) :
    (c * H / 2) / (c * Real.sqrt (G * rho)) = Zk / 2 := by
  have hZ := sqrt_H G rho
  have hsqrtG : 0 < Real.sqrt (G * rho) := Real.sqrt_pos.mpr (by positivity)
  rw [hH, hZ]
  field_simp [hc.ne', hsqrtG.ne']

theorem sphere_own_kappa_ne_half :
    Zk / 2 ≠ 1 / 2 := by
  unfold Zk
  intro h
  have hZ : Real.sqrt (8 * Real.pi / 3) = 1 := by linarith
  have hsq : 8 * Real.pi / 3 = 1 := by
    rw [← Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
    rw [hZ]
    norm_num
  have hpi : Real.pi = 3 / 8 := by linarith
  nlinarith [Real.pi_gt_three]

theorem tvp_sphere_match_iff
    (alpha f : ℝ) (ha : 0 < alpha) (hf : 0 < f) :
    alpha / 2 = Zk / (2 * f) ↔ f = Zk / alpha := by
  have hZpos : 0 < Zk := by
    unfold Zk
    apply Real.sqrt_pos.mpr
    positivity
  constructor
  · intro h
    have h2 : alpha * f = Zk := by
      field_simp [ha.ne', hf.ne', hZpos.ne'] at h
      linarith
    field_simp [ha.ne', hf.ne', hZpos.ne']
    linarith
  · intro h
    rw [h]
    field_simp [ha.ne', hZpos.ne']

#print axioms kappa_alpha_family
#print axioms alpha_half_iff
#print axioms unruh_kappa_pi
#print axioms sphere_kappa_footing
#print axioms sphere_own_kappa
#print axioms sphere_own_kappa_ne_half
#print axioms tvp_sphere_match_iff
