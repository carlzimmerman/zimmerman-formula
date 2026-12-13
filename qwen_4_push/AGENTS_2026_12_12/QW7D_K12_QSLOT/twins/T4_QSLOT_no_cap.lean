/-
TWIN T4 (QW7D_QSLOT) — MUST FAIL TO COMPILE. The no-go theorem with the frozen cap `|p| <= 1/2`
DELETED: the bound |1 + C| <= u^2/2 is not available without it, so the contradiction cannot be
reached. A twin that compiles would mean the cap is not load-bearing.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
import QW7D_QSLOT

namespace QW7D

theorem twin_no_cap {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (h12 : u1 ≤ u2) (hu1 : 0 < u1) (hu1lt : u1 < 1) (heta : eta ≠ 0)
    (hbal : MemberBalance Cm eta u1 u2) : False := by
  have hu1ne : u1 ≠ 0 := ne_of_gt hu1
  have hb := hbal u1 (Set.mem_Icc.mpr ⟨le_rfl, h12⟩)
  have hu2 : (0 : ℝ) < u1 ^ 2 := by
    rw [sq]
    exact mul_self_pos.mpr hu1ne
  have hden : (0 : ℝ) < u1 ^ 2 + |Bsym Cm eta u1| :=
    add_pos_of_pos_of_nonneg hu2 (abs_nonneg _)
  have := balance_mul hu1ne hb
  linarith

end QW7D
