import Mathlib
/-! Review of P2F. `blind_and_tied`: a rule can see only the sum, be blind to every constant (the law's included),
leave a fixed positive energy, keep a0 fixed, and still carry any kappa. Blindness takes V out of the leftover, not kappa out of the world.
`third_in_fork`: P2F's third branch is blind to matter's constants, so it sits inside the first alternative of P2F's `fork`. -/
namespace P2FR

theorem blind_and_tied {κ c G d : ℝ} (hd : 0 < d) (hG : 0 < G) :
    ∃ (D A : ℝ → ℝ → ℝ) (S : ℝ → ℝ), (∀ C X, D C X = S (C + X)) ∧ (∀ x k, S (x + k) = S x) ∧ (∀ C X, 0 < D C X) ∧
      (∀ C X, A C X = A 0 0) ∧ ∀ C X, A C X ^ 2 = κ ^ 2 * c ^ 2 * G * D C X := by
  refine ⟨fun _ _ => d, fun _ _ => κ * c * √(G * d), fun _ => d, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => hd,
    fun _ _ => rfl, fun _ _ => ?_⟩
  show (κ * c * √(G * d)) ^ 2 = κ ^ 2 * c ^ 2 * G * d
  rw [mul_pow, Real.sq_sqrt (by positivity)]; ring

noncomputable def left (C X : ℝ) : ℝ := (1 - 4 / 4) * C + (1 - 0 / 4) * X

theorem third_in_fork (X : ℝ) : ∀ C k, left (C + k) X = left C X := by
  intro C k; unfold left; ring

end P2FR
#print axioms P2FR.blind_and_tied
#print axioms P2FR.third_in_fork
