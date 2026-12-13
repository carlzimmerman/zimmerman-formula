import QW6LagField

/-! Control for W2: the proved bound `‖V'‖ <= M` in the explicit constant. Compiles. -/

open Set Filter
open QW6Lag

example {u1 u2 : ℝ} (D : LagData u1 u2) (y : Lag2 u1 u2) :
    ‖(D.lagField y).2‖ ≤ D.MV :=
  D.norm_snd_lagField_le y

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
