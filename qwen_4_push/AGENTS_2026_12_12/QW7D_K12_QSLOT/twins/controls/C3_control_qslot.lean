/-
CONTROL C3 (QW7D_QSLOT) — MUST COMPILE. The Q-slot algebra: W'(p) = 0 iff p = 0 at p = 0, and
W'(1/2) != 0.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
import QW7D_QSLOT

namespace QW7D

theorem control_qslot : Wp 0 = 0 ∧ Wp (1 / 2) ≠ 0 := by
  refine ⟨?_, ?_⟩
  · exact (qslot_zero_iff (by norm_num : |(0 : ℝ)| < 1)).mpr rfl
  · intro h
    have h1 := (qslot_zero_iff (by norm_num : |(1 / 2 : ℝ)| < 1)).mp h
    norm_num at h1

end QW7D
