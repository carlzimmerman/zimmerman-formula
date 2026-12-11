/- HCK1 A4 MUTATE twin: every theorem here is false and must fail to compile (exit 1). -/
import Mathlib

namespace HCK1A4M

noncomputable def Gcap (a c H γ k : ℝ) : ℝ := -a * c * k ^ 2 / (a + k ^ 2 / (H + γ * k ^ 2))

/-- M1 claims the capped J term still bounds the growth (false: it is unbounded). -/
theorem M1_capped_bounded : ∃ B : ℝ, ∀ k : ℝ, Gcap 1 (-1) 1 1 k ≤ B := by
  refine ⟨2, fun k => ?_⟩
  unfold Gcap
  have hd : 0 < (1:ℝ) + k ^ 2 / (1 + 1 * k ^ 2) := by positivity
  rw [div_le_iff₀ hd]
  nlinarith [sq_nonneg k]

/-- M2 claims Q < 1 gives Π < 0 under the record relation (false: it gives Π > 0). -/
theorem M2_wrong_sign (Pi : ℝ) (h : 1 * Pi = -1 * (1/2) * ((1/2:ℝ) - 1)) : Pi < 0 := by
  linarith

/-- M3 claims the transparent-interface determinant vanishes at μ = 1 (false: it is -2). -/
theorem M3_det_zero : !![(1:ℂ), -1; -1, -1].det = 0 := by
  rw [Matrix.det_fin_two_of]; ring

end HCK1A4M
