/-
GFL2N_False: statements like those of GFL2N_Paper with one factor or term changed are FALSE. So the true ones are not empty words.
Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 are FITTED.
-/
import GFL2N_Paper
open Real Set MeasureTheory
namespace GFL2N
noncomputable section

theorem law_at : law 1 (1 / 2) = 1 := ((law_iff (g := 1) one_pos (by norm_num) one_pos).1 (by norm_num)).symm

/-- the law for weak pulls alone, g^2 = a0 gN, is another one -/
theorem false_weak_law : ¬ ∀ a0 x : ℝ, 0 < a0 → 0 < x → law a0 x ^ 2 / a0 = x := by
  intro h
  have := h 1 (1 / 2) one_pos (by norm_num)
  rw [law_at] at this
  norm_num at this

/-- without the small term 0.003 E some fluxes have no push at all -/
theorem false_push_without_eps : ¬ ∀ D0 D : ℝ, 0 ≤ D0 → D0 ≤ D → ∃ E : ℝ, 0 ≤ E ∧ flux D0 0 E = D := by
  intro h
  obtain ⟨E, hE, h1⟩ := h 0 1 le_rfl zero_le_one
  unfold flux at h1
  rw [max_eq_right (by positivity), zero_mul, add_zero, div_eq_one_iff_eq (by positivity)] at h1
  linarith

/-- the law's error at the edge is more than 3 per cent -/
theorem false_within_3 : ¬ ∀ a0 g : ℝ, 0 < a0 → 0.08 * a0 ≤ g → 0.003 * g ≤ 0.03 * (g ^ 2 / (a0 + g)) := by
  intro h
  have := h 1 0.08 one_pos (by norm_num)
  norm_num at this

/-- a = 8 kpc puts a quarter, not half, inside 8 kpc -/
theorem false_half_inside : ¬ ∀ M : ℝ, ball M 8 8 = M / 2 := by
  intro h
  have := h 1
  unfold ball at this
  norm_num at this

/-- the edge without the factor 1.08 -/
theorem false_edge : ¬ ∀ GM a a0 R : ℝ, 0 < GM → 0 < a0 → 0 < a → 0 < R → (law a0 (GM / (R + a) ^ 2) = 0.08 * a0 ↔ (R + a) ^ 2 = GM / (0.0064 * a0)) := by
  intro h
  have h1 := (h 0.0064 (1 / 2) 1 (1 / 2) (by norm_num) one_pos (by norm_num) (by norm_num)).2 (by norm_num)
  have h2 := (edge (GM := 0.0064) (a := 1 / 2) (a0 := 1) (R := 1 / 2) (by norm_num) one_pos (by norm_num) (by norm_num)).1 h1
  norm_num at h2

/-- the pair does not lose the share q of the square of its relative speed -/
theorem false_energy : ¬ ∀ q v w : ℝ, ‖v‖ ^ 2 + ‖w‖ ^ 2 - (‖after q v w‖ ^ 2 + ‖after q w v‖ ^ 2) = q * ‖v - w‖ ^ 2 := by
  intro h
  have h1 := h 1 1 0
  rw [energy_lost] at h1
  norm_num at h1

end
end GFL2N
