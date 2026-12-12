import ELV1.Host7

open Set Filter Topology MeasureTheory Finset Matrix

namespace ELV1.D3

theorem energy_transfer_control {K : ℝ} {M : Matrix (Fin 3) (Fin 3) ℝ} (hM : M.det ≠ 0) {ψ : (Fin 4 → ℝ) → ℝ}
    (hψ : ContDiff ℝ 2 ψ) (t : ℝ) :
    energy (fun _ => K) (fun i j _ => if i = j then 1 else 0) (fun w => ψ (liftM M w)) t =
      |M.det|⁻¹ * energy (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ t := by
  have hψ1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  have hpc : ∀ μ, Continuous (pdi ψ μ) := fun μ => continuous_pdi hψ1 μ
  have hc : Continuous fun x => eDen (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ (emb t x) := by
    have : Continuous (eDen (fun _ => K) (fun i j _ => (M * Mᵀ) i j) ψ) := by
      unfold eDen
      refine continuous_const.mul ((continuous_const.mul ((hpc 0).pow 2)).add ?_)
      exact continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ =>
        (continuous_const.mul (hpc _)).mul (hpc _)
    exact continuous_slice this t
  unfold energy
  simp only [eDen_transfer M hψ1 t]
  exact integral_comp_mulVec hM hc

end ELV1.D3
