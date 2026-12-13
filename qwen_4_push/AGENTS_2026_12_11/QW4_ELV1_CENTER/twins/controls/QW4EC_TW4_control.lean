import QW4EC_Centr

/-! Control for TW4 (must COMPILE): the off-centre local conservation identity as frozen. -/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

theorem control_TW4_conservation_offcentre {ψ : (Fin 4 → ℝ) → ℝ} {z : Fin 4 → ℝ}
    (hψ : ContDiffAt ℝ 2 ψ z) (hz : (Fin.tail z : Fin 3 → ℝ) ≠ 0)
    (hwave : (1 : ℝ) * pdi (pdi ψ 0) 0 z =
      ∑ j : Fin 3, pdi (gflux (GALift 1 1 1) ψ j) j.succ z) :
    pdi (eDen (fun _ => (1 : ℝ)) (GALift 1 1 1) ψ) 0 z =
      ∑ j : Fin 3, pdi (ecur (GALift 1 1 1) ψ j) j.succ z :=
  local_conservation (K := fun _ => (1 : ℝ)) (G := GALift 1 1 1) (x := z) hψ
    (differentiableAt_const 1) (fun i j => GALift_differentiableAt one_pos (by norm_num) one_pos i j hz)
    (pdi_const 1 0) (fun i j => GALift_pdi_zero one_pos (by norm_num) one_pos i j hz)
    (fun i j => GALift_comm one_pos (by norm_num) one_pos i j z) hwave

end QW4EC
