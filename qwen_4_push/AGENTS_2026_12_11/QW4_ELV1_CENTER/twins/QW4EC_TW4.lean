import QW4EC_Centr

/-! TW4 (must FAIL): the pointwise local conservation identity asserted AT the centre worldline.
    The flux is not differentiable at the centre, so the identity has no pointwise meaning there. -/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

theorem twin_TW4_conservation_centre {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiffAt ℝ 2 ψ (emb 0 0))
    (hwave : (1 : ℝ) * pdi (pdi ψ 0) 0 (emb 0 0) =
      ∑ j : Fin 3, pdi (gflux (GALift 1 1 1) ψ j) j.succ (emb 0 0)) :
    pdi (eDen (fun _ => (1 : ℝ)) (GALift 1 1 1) ψ) 0 (emb 0 0) =
      ∑ j : Fin 3, pdi (ecur (GALift 1 1 1) ψ j) j.succ (emb 0 0) :=
  local_conservation (K := fun _ => (1 : ℝ)) (G := GALift 1 1 1) (x := emb 0 0) hψ
    (differentiableAt_const 1) (fun i j => GALift_differentiableAt one_pos (by norm_num) one_pos i j
      (z := emb 0 0) (by rw [tail_emb]; simp [sq3])) (pdi_const 1 0)
    (fun i j => by rw [tail_emb]; simp [sq3]) (fun i j => GALift_comm one_pos (by norm_num) one_pos i j _)
    hwave

end QW4EC
