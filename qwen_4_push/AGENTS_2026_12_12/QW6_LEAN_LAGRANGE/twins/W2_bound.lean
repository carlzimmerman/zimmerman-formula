import QW6LagField

/-! Twin W2: the bound. The mutation replaces `M` by `M - 1`: the proved bound would be one unit
too weak, which the explicit constant never allows. Fails on content. -/

open Set Filter
open QW6Lag

example {u1 u2 : ℝ} (D : LagData u1 u2) (y : Lag2 u1 u2) :
    ‖(D.lagField y).2‖ ≤ D.MV - 1 := by
  have h := D.norm_snd_lagField_le y
  linarith [D.MV_nonneg]

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
