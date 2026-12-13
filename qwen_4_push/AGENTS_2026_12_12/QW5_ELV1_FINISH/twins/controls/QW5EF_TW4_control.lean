import QW5EF_Energy

/-!
# QW5EF_TW4_control — the mutation of TW4 undone (must COMPILE)

Lane QW5_ELV1_FINISH, wave 2026-12-12. States the OFF-CENTRE pointwise conservation identity as
frozen (the form F3 uses, a.e. in y) and proves it.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF_TW4C

open ELV1.D3

theorem control_local_conservation_off {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (A : ℝ) {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) {z : Fin 4 → ℝ} (hz : Fin.tail z ≠ 0)
    (hwave : A * pdi (pdi ψ 0) 0 z =
      ∑ j : Fin 3, pdi (gflux (QW4EC.GALift a0 k R0) ψ j) j.succ z) :
    pdi (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) 0 z =
      ∑ j : Fin 3, pdi (ecur (QW4EC.GALift a0 k R0) ψ j) j.succ z :=
  local_conservation (K := fun _ => A) (G := QW4EC.GALift a0 k R0) (ψ := ψ)
    (x := z) hψ.contDiffAt (differentiableAt_const A)
    (fun i j => QW4EC.GALift_differentiableAt ha hk hR0 i j hz) (pdi_const A 0)
    (fun i j => QW4EC.GALift_pdi_zero ha hk hR0 i j hz)
    (fun i j => QW4EC.GALift_comm ha hk hR0 i j _) hwave

end QW5EF_TW4C
