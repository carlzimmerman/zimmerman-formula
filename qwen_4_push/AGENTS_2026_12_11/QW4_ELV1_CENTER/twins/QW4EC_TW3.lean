import QW4EC_Mor

/-! TW3 (must FAIL): the Morawetz identity with the bulk sign flipped — a negative bulk presented as
    positive. The record's identity fixes the sign of bulkG; flipping it cannot be absorbed. -/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

theorem twin_TW3_bulk_sign_flipped {A : ℝ} {a : Fin 3 → (Fin 4 → ℝ) → ℝ} {b ψ : (Fin 4 → ℝ) → ℝ}
    {z : Fin 4 → ℝ} (hψ : ContDiffAt ℝ 2 ψ z) (ha : ∀ j, DifferentiableAt ℝ (a j) z)
    (hb : ContDiffAt ℝ 2 b z) (hz : (Fin.tail z : Fin 3 → ℝ) ≠ 0)
    (ha0 : ∀ j, pdi (a j) 0 z = 0) (hb0 : pdi b 0 z = 0) :
    (A * pdi (pdi ψ 0) 0 z - ∑ j : Fin 3, pdi (gflux (GALift 1 1 1) ψ j) j.succ z) *
        mult a b ψ z =
      pdi (mden A a b ψ) 0 z +
        ∑ j : Fin 3, pdi (mcurG A a b (GALift 1 1 1) ψ j) j.succ z +
        -bulkG A a b (GALift 1 1 1) ψ z := by
  rw [morawetz_identity_gal one_pos (by norm_num) one_pos hψ ha hb hz ha0 hb0]
  ring

end QW4EC
