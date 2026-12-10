import ELV2.Unique

open Set Filter Topology MeasureTheory Finset

namespace ELV2

variable {n : ℕ}

theorem formB_strong_unique_twin {G a0 : ℝ} (ha : 0 < a0) {ρ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} {φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ} (hab : a ≤ b)
    (h1 : ContDiff ℝ 1 φ₁) (h2 : ContDiff ℝ 1 φ₂)
    (hV1 : ∀ i, ContDiff ℝ 1 (fun x => JB a0 (grad φ₁ x) i))
    (hV2 : ∀ i, ContDiff ℝ 1 (fun x => JB a0 (grad φ₂ x) i))
    (he1 : ∀ x ∈ openBox a b, divV (fun i x => JB a0 (grad φ₁ x) i) x = 4 * Real.pi * G * ρ x)
    (he2 : ∀ x ∈ openBox a b, divV (fun i x => JB a0 (grad φ₂ x) i) x = 4 * Real.pi * G * ρ x)
    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :
    ∀ x ∈ Icc a b, φ₁ x = φ₂ x :=
  strong_unique hab (JB_strictMono ha) (JB_continuous ha) h1 h2 hV1 hV2 he1 he2 hbd

end ELV2
