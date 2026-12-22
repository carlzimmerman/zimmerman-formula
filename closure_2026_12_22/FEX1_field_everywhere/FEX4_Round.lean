import FEX4_Smooth
import Mathlib

/-! FEX4, the part of the page that the frozen `RoundSmooth` leaves out. Written by the independent reviewer. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX4.R
open Astra63.Gap (Space)
open FEX1.A23
/-- the part of the page that `RoundSmooth` leaves out: for a round smooth body the one continuous field is at every point the gradient of a C^1 potential -/
theorem roundSmoothC1 (K : SOB1.Coef) (f : Space → ℝ) (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) (h0 : ∀ x, 0 ≤ f x)
    (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) : ∃ p, FEX1.Round K f p ∧ FEX2.Isolated K f p ∧ Continuous p ∧
    (∃ u, ContDiff ℝ 1 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = p x) ∧ ∀ g, FEX2.Isolated K f g → Continuous g → g = p := by
  obtain ⟨p, hR, hI, hC, hu⟩ := FEX4.roundSmooth K f hf hc h0 hr
  have hPc := P_continuous K hf.continuous h0
  have hP : FEX1.Round K f (P K f) := P_round K hf.continuous h0 hr
  have e : p = P K f := by
    have hae : ∀ᵐ x : Space ∂volume, p x = P K f x := by
      have : ∀ᵐ x : Space ∂volume, x ≠ 0 := by simp [ae_iff]
      filter_upwards [this] with x hx
      have hd := FEX2.C.dpos K
      have ha := K.a0_pos
      have hx' := norm_pos_iff.2 hx
      have hA : 4 * Real.pi * ‖x‖ ^ 2 * (2 * K.c / K.a0 ^ 2) ≠ 0 := by positivity
      have h1 := mul_left_cancel₀ hA ((hR.law x hx).trans (hP.law x hx).symm)
      have h2 : ‖p x‖ = ‖P K f x‖ :=
        (FEX2.C.tt_unique ha (norm_nonneg _) h1).trans (FEX2.C.tt_unique ha (norm_nonneg _) rfl).symm
      obtain ⟨k, hk, e1⟩ := hR.along x
      obtain ⟨m, hm, e2⟩ := hP.along x
      rw [e1, e2, norm_smul, norm_smul, Real.norm_of_nonneg hk, Real.norm_of_nonneg hm] at h2
      rw [e1, e2, mul_right_cancel₀ hx'.ne' h2]
    exact (Continuous.ae_eq_iff_eq volume hC hPc).1 hae
  refine ⟨p, hR, hI, hC, ⟨fun x => U K f ‖x‖, ?_, fun x => ?_⟩, hu⟩
  · rw [contDiff_one_iff_hasFDerivAt]
    exact ⟨fun x => innerSL ℝ (P K f x), (innerSL ℝ).continuous.comp hPc, pot_deriv K hf.continuous hr⟩
  · rw [e, gradient, (pot_deriv K hf.continuous hr x).fderiv]
    apply ext_inner_right ℝ; intro v; simp
end FEX4.R
#print axioms FEX4.R.roundSmoothC1
