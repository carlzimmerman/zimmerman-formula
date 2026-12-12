import ELV1.Host7

open Set Filter Topology MeasureTheory Finset Matrix

namespace ELV1.D3

theorem host_to_mink_control {K : ℝ} (M : Matrix (Fin 3) (Fin 3) ℝ) {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ)
    {z : Fin 4 → ℝ}
    (hw : K * pdi (pdi ψ 0) 0 (liftM M z) =
      ∑ j : Fin 3, pdi (gflux (fun i j _ => (M * Mᵀ) i j) ψ j) j.succ (liftM M z)) :
    K * pdi (pdi (fun w => ψ (liftM M w)) 0) 0 z = 1 * slap (fun w => ψ (liftM M w)) z := by
  rw [pdiM2_zero hψ, hw, host_div _ hψ]
  unfold slap
  simp only [pdiM2_succ hψ, one_mul, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three]
  ring

end ELV1.D3
