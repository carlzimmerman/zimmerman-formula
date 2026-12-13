import QW5EF_Energy

/-!
# QW5EF_TW3_control — the mutation of TW3 undone (must COMPILE)

Lane QW5_ELV1_FINISH, wave 2026-12-12. States F1 as frozen and proves it.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF_TW3C

open ELV1.D3

theorem control_slice_deriv {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (A : ℝ)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (t : ℝ) (y : Fin 3 → ℝ) :
    HasDerivAt (fun s => eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ (emb s y))
      (QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t y)) t :=
  QW5EF.hasDerivAt_eDen_gal ha hk hR0 A hψ t y

end QW5EF_TW3C
