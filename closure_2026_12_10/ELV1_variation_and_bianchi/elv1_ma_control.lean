import ELV1.Radial

open Set Filter Topology MeasureTheory intervalIntegral

namespace ELV1
open DRV1

theorem radial_stationary_iff_control {G a0 a b : ℝ} (hG : 0 < G) (ha : 0 < a0) (hab : a < b)
    {φ φ1 φ2 ρ : ℝ → ℝ}
    (hφ : ∀ r ∈ Icc a b, HasDerivAt φ (φ1 r) r) (hφ1 : ∀ r ∈ Icc a b, HasDerivAt φ1 (φ2 r) r)
    (hφ2 : ContinuousOn φ2 (Icc a b)) (hg : ∀ r ∈ Icc a b, 0 < φ1 r) (hρ : ContinuousOn ρ (Icc a b)) :
    Stationary (fun r => r ^ 2) (fun r => r ^ 2 * ρ r) (Lrad G a0) a b φ ↔
      ∀ r ∈ Icc a b, HasDerivAt (fun s => s ^ 2 * (muB (φ1 s / a0) * φ1 s))
        (G * (4 * Real.pi * r ^ 2 * ρ r)) r := by
  have hpi := Real.pi_pos
  have hφ1c : ContinuousOn φ1 (Icc a b) := fun r hr => (hφ1 r hr).continuousAt.continuousWithinAt
  have hJ'c : ContinuousOn (Jrad' G a0 φ1 φ2) (Icc a b) := by
    unfold Jrad' Qf'
    refine (continuousOn_const.mul continuousOn_id |>.mul
      ((Lrad'_continuous hG ha).comp_continuousOn hφ1c)).add
      (continuousOn_id.pow 2 |>.mul (ContinuousOn.mul ?_ hφ2))
    refine ContinuousOn.div (hφ1c.mul (continuousOn_const.add hφ1c))
      (continuousOn_const.mul ((continuousOn_const.add hφ1c).pow 2)) (fun r hr => ?_)
    have := hg r hr
    have : 0 < a0 + φ1 r := by linarith
    positivity
  rw [stationary_iff_EL (k := fun r => r ^ 2) (j := fun r => r ^ 2 * ρ r) (J' := Jrad' G a0 φ1 φ2) (φ1 := φ1) hab (Lrad_hasDeriv hG ha)
    (Lrad'_continuous hG ha) (continuous_pow 2).continuousOn
    ((continuous_pow 2).continuousOn.mul hρ) hφ hφ1c
    (fun r hr => Jrad_hasDeriv hG ha (hφ1 r hr) (hg r hr)) hJ'c]
  have hflux : ∀ r ∈ Icc a b, HasDerivAt (fun s => s ^ 2 * (muB (φ1 s / a0) * φ1 s))
      (4 * Real.pi * G * Jrad' G a0 φ1 φ2 r) r := by
    intro r hr
    have h := (Jrad_hasDeriv hG ha (hφ1 r hr) (hg r hr)).const_mul (4 * Real.pi * G)
    refine h.congr_of_eventuallyEq ?_
    filter_upwards [(hφ1 r hr).continuousAt.eventually (lt_mem_nhds (hg r hr))] with s hs
    exact drv1_flux_eq hG ha hs
  constructor
  · intro h r hr
    refine (hflux r hr).congr_deriv ?_
    rw [h r hr]; ring
  · intro h r hr
    have hu := (hflux r hr).unique (h r hr)
    have h4 : (4 * Real.pi * G) ≠ 0 := by positivity
    have : 4 * Real.pi * G * Jrad' G a0 φ1 φ2 r = 4 * Real.pi * G * (r ^ 2 * ρ r) := by
      rw [hu]; ring
    exact mul_left_cancel₀ h4 this

end ELV1
