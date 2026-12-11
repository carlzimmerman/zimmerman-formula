import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.GL

variable {n : ℕ}

open SOB1 (Pt Vec Box)
open ELV1.D3 (pdi IsTestU)

theorem cutoff_mem_twin (B : Box n) (c : Pt n) {Ω : Set (Pt n)} (hΩ : MeasurableSet Ω) {u : Pt n → ℝ}
    {G : Pt n → Vec n} (h : IsH1 Ω u G) {ψ : Pt n → ℝ} (hψ : ContDiff ℝ 1 ψ ∧ HasCompactSupport ψ) (hsub : ∀ x ∈ Ω, x + c ∈ B.Q) :
    ∃ z : Box.V n, (B.U z : Pt n → ℝ) =ᵐ[B.μ] (fun y => ψ (y + -c) * u (y + -c)) ∧
      (B.Grad z : Pt n → Vec n) =ᵐ[B.μ] fun y => ψ (y + -c) • G (y + -c) + u (y + -c) • Box.gradVec ψ (y + -c) :=
  isH1c_mem B c (cutoff_isH1c hΩ h hψ) hsub

end SOB1.GL
