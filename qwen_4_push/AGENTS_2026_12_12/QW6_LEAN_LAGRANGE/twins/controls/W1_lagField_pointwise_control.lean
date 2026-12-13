import QW6LagField

/-! Control for W1: the congruence with the mutation undone — the field at a label is unchanged when
only non-read slots change. Compiles. -/

open Set Filter
open QW6Lag

example {u1 u2 : ℝ} (D : LagData u1 u2) (y z : Lag2 u1 u2) (lam : Icc u1 u2)
    (hX : y.1 lam = z.1 lam) (hV : y.2 lam = z.2 lam) :
    (D.lagField y).2 lam = (D.lagField z).2 lam :=
  (D.lagField_pointwise y z lam hX hV).2

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
