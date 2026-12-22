import Mathlib
/-! Audit: what `Picks` does and does not give for the TOTAL pull y + u (parallel pulls, real numbers). -/
def Picks (H : ℝ → ℝ → ℝ) (N P y u : ℝ) : Prop := ∀ y' u' : ℝ, H y u - N * y - P * u ≤ H y' u' - N * y' - P * u'

/-- the premise of `share_fork` can hold, its conclusion too, and ordinary matter of the smaller share still feels 2.8 N (N = 1, f = 0.156, p = 0.04) -/
theorem total_not_bounded : ∃ H : ℝ → ℝ → ℝ, Picks H 1 0.156 1 0 ∧ Picks H 1 0.04 3 (-0.2) := by
  classical
  refine ⟨fun y u => if y = 1 ∧ u = 0 then 1 / 2 else if y = 3 ∧ u = -0.2 then 2.48 else 3 + y ^ 2 + u ^ 2, ?_, ?_⟩ <;> intro y u <;> dsimp only <;> split_ifs <;> first | (simp_all; done) | (simp_all; norm_num; done) | (norm_num at *; nlinarith [sq_nonneg (y - 1 / 2), sq_nonneg (u - 0.078), sq_nonneg u, sq_nonneg (u - 0.02)]) | (norm_num at *; simp_all; norm_num)

/-- the repaired statement, from three states: the mix is Newton's at N (y = N, u = 0) and its energy at N' = N (1 - p) / (1 - f) is Newton's too; then the total for the smaller share is at most (N + N') / 2 -/
theorem total_bound {H : ℝ → ℝ → ℝ} {f p N M y u : ℝ} (hM : M * (1 - f) = N * (1 - p)) (hN : N < M)
    (h : Picks H N (p * N) y u) (mix : H N 0 = N ^ 2 / 2) (mixM : Picks H M (f * M) M 0) (hMM : H M 0 = M ^ 2 / 2) : y + u ≤ (N + M) / 2 := by
  have a := h N 0
  have b := mixM y u
  rw [mix] at a; rw [hMM] at b
  have e : f * M - p * N = M - N := by linarith
  have k : (M - N) * (y + u) ≤ (M - N) * ((N + M) / 2) := by
    have : f * M * u = p * N * u + (M - N) * u := by linear_combination u * e
    nlinarith
  exact le_of_mul_le_mul_left k (by linarith)
#print axioms total_not_bounded
#print axioms total_bound
