import QW7CVA_Content

/-!
QW7_CERT_V2_AUDIT control T3 — the twin with its mutation undone: the full 3-fold pointwise
statement (identity 1, identity 2, identity 3). Must COMPILE; its printed type has 3 top-level
conjuncts against the twin's 2.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/

namespace QW7CVATwin3Control

open TheoryOfGravity

theorem stationary_full {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (he : eta ≠ 0) (hu1 : 0 < u1)
    (hbal : QW7CVA.MemberBalance Cm eta u1 u2) (u : ℝ) (hu : u ∈ Set.Icc u1 u2) :
    (deriv (deriv Cm) u - 2 * deriv Cm u / u
        = -eta ^ 2 * (QW7CVA.MemberCharge Cm eta u - Cm u)
            / (1 - |(QW7CVA.MemberCharge Cm eta u - Cm u) / u ^ 2|)) ∧
    (|(QW7CVA.MemberCharge Cm eta u - Cm u) / u ^ 2| < 1) ∧
    ((QW7CVA.MemberCharge Cm eta u - Cm u) / u ^ 2
        / (1 - |(QW7CVA.MemberCharge Cm eta u - Cm u) / u ^ 2|)
      = (1 + QW7CVA.MemberCharge Cm eta u) / u ^ 2) :=
  QW7CVA.stationary_pointwise he hu1 hbal u hu

#check QW7CVATwin3Control.stationary_full

end QW7CVATwin3Control

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
