import QW5EF_Energy

/-!
# QW5EF_TW1 — TWIN 1: the O(|x|) centre regularity DROPPED (must FAIL on content)

Lane QW5_ELV1_FINISH, wave 2026-12-12. Mutation: the criteria's C-c (iii) says `galG` is only
O(|x|) at the centre; this twin claims the medium is C^1 AT the centre, i.e. drops that regularity.
FALSE for k > 0. The proof fails where the falsehood enters: `sq3 0 ≠ 0` is not provable.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF_TW1

open ELV1.D3

theorem twin_galG_contDiffAt_centre {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) : ContDiffAt ℝ 1 (galG a0 k R0 i j) 0 := by
  have h := QW4EC.galG_contDiffAt (a0 := a0) (k := k) (R0 := R0) ha hk hR0 i j
    (x := (0 : Fin 3 → ℝ)) ?_
  · exact h.of_le (by norm_num)
  · -- the mutation: the centre is claimed to be an off-centre point
    simp [sq3]

end QW5EF_TW1
