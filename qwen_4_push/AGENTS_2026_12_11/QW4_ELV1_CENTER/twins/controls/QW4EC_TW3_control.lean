import QW4EC_Mor

/-! Control for TW3 (must COMPILE): the Morawetz identity at the galaxy medium, bulk sign as frozen. -/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

theorem control_TW3_bulk_sign {A : ℝ} {a : Fin 3 → (Fin 4 → ℝ) → ℝ} {b ψ : (Fin 4 → ℝ) → ℝ}
    {z : Fin 4 → ℝ} (hψ : ContDiffAt ℝ 2 ψ z) (ha : ∀ j, DifferentiableAt ℝ (a j) z)
    (hb : ContDiffAt ℝ 2 b z) (hz : (Fin.tail z : Fin 3 → ℝ) ≠ 0)
    (ha0 : ∀ j, pdi (a j) 0 z = 0) (hb0 : pdi b 0 z = 0) :
    (A * pdi (pdi ψ 0) 0 z - ∑ j : Fin 3, pdi (gflux (GALift 1 1 1) ψ j) j.succ z) *
        mult a b ψ z =
      pdi (mden A a b ψ) 0 z +
        ∑ j : Fin 3, pdi (mcurG A a b (GALift 1 1 1) ψ j) j.succ z +
        bulkG A a b (GALift 1 1 1) ψ z :=
  morawetz_identity_gal one_pos (by norm_num) one_pos hψ ha hb hz ha0 hb0

end QW4EC
