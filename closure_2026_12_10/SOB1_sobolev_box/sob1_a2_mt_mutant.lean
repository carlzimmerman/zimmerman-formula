import SOB1

open MeasureTheory Real Set

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

theorem miranda_talenti_twin (f : B.L2Q) : ∑ i, ∑ j, ‖B.D2 f i j‖ ^ 2 = ∑' k, B.lam k * (inner ℝ (B.phiL k) (B.U (B.poissonSol f))) ^ 2 := by
  have h := hasSum_sum (s := Finset.univ) fun i _ => hasSum_sum (s := Finset.univ) fun j _ => B.D2_norm_sq f i j
  refine h.unique ((B.cf2_hasSum f).congr_fun fun k => ?_)
  have hl := B.lam_pos k
  simp only [mul_pow, div_pow]
  rw [show (∑ i, ∑ j, B.cf2 f k ^ 2 / B.lam k ^ 2 * B.sc k i j ^ 2)
      = B.cf2 f k ^ 2 / B.lam k ^ 2 * ∑ i, ∑ j, B.sc k i j ^ 2 by simp [Finset.mul_sum], B.sum_sc_sq]
  field_simp

end Box

end SOB1
