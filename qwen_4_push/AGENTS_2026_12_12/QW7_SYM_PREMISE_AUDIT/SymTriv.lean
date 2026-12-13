import Mathlib
def SymmetriserExists : Prop :=
  ∃ (k1 k2 : ℚ) (H : Matrix (Fin 2) (Fin 2) ℚ),
    k1 ≠ 0 ∧ k2 ≠ 0 ∧ ∀ x : Fin 2 → ℚ, x ≠ 0 → 0 < ∑ i, x i * (H.mulVec x) i

theorem symmetriserExists_trivial : SymmetriserExists := by
  refine ⟨1, 1, 1, one_ne_zero, one_ne_zero, fun x hx => ?_⟩
  simp only [Matrix.one_mulVec]
  have : ∃ i, x i ≠ 0 := by
    by_contra h; push Not at h; exact hx (funext h)
  obtain ⟨i, hi⟩ := this
  have hpos : 0 < x i * x i := mul_self_pos.mpr hi
  calc (0:ℚ) < x i * x i := hpos
    _ ≤ ∑ j, x j * x j := Finset.single_le_sum (f := fun j => x j * x j)
          (fun j _ => mul_self_nonneg (x j)) (Finset.mem_univ i)
#print axioms symmetriserExists_trivial
