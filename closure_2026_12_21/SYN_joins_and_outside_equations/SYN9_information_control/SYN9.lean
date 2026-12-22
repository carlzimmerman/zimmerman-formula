import Mathlib
/-! SYN9 exact statements. Information only; kappa = 1/2 FITTED. -/
namespace SYN9
/-- A response with any finite slope at zero source cannot have the square root as its weak limit. -/
theorem no_finite_slope : ¬ ∃ C : ℝ, ∀ x : ℝ, 0 < x → Real.sqrt x ≤ C * x := by
  rintro ⟨C, h⟩
  have h1 := h 1 one_pos
  rw [Real.sqrt_one] at h1
  have hC : 1 ≤ C := by linarith
  have hp : (0:ℝ) < 1 / (2 * C) := by positivity
  have h2 := h ((1 / (2 * C)) ^ 2) (by positivity)
  rw [Real.sqrt_sq hp.le] at h2
  have : C * (1 / (2 * C)) ^ 2 = (1 / (2 * C)) / 2 := by field_simp; try ring
  rw [this] at h2; linarith
/-- The volume-filling quarter 1/(d+1) and the law's quarter 1/(2(d-1)) agree in three dimensions only. -/
theorem quarters_meet (d : ℕ) (hd : 2 ≤ d) : d + 1 = 2 * (d - 1) ↔ d = 3 := by omega
/-- If a turn carries g to -g, a scalar that ignores turns and is odd vanishes at g. -/
theorem no_two_sides {V : Type*} [AddCommGroup V] (f : V → ℝ) (R : V → V) (g : V)
    (hR : R g = -g) (inv : f (R g) = f g) (odd : f (-g) = -f g) : f g = 0 := by
  rw [hR, odd] at inv; linarith
end SYN9
