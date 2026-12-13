import QW7CVA_Content

/-!
QW7_CERT_V2_AUDIT twin T3 — ONE CONJUNCT DELETED from the 3-fold stationary statement.

`StationaryMember` carries three identities; this twin prints only identities 1 and 3 (the cap is
dropped) and proves them from the full theorem. It COMPILES — as a legitimate weakening — so the
rejection must come from the conjunct-count/content check: 2 top-level conjuncts where the register
requires 3. The control prints the full 3-fold statement.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/

namespace QW7CVATwin3

open TheoryOfGravity

/-- The mutation: identity 2 (the cap `|p| < 1`) deleted from the pointwise statement. -/
theorem stationary_dropped_cap {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (he : eta ≠ 0) (hu1 : 0 < u1)
    (hbal : QW7CVA.MemberBalance Cm eta u1 u2) (u : ℝ) (hu : u ∈ Set.Icc u1 u2) :
    (deriv (deriv Cm) u - 2 * deriv Cm u / u
        = -eta ^ 2 * (QW7CVA.MemberCharge Cm eta u - Cm u)
            / (1 - |(QW7CVA.MemberCharge Cm eta u - Cm u) / u ^ 2|)) ∧
    ((QW7CVA.MemberCharge Cm eta u - Cm u) / u ^ 2
        / (1 - |(QW7CVA.MemberCharge Cm eta u - Cm u) / u ^ 2|)
      = (1 + QW7CVA.MemberCharge Cm eta u) / u ^ 2) := by
  exact ⟨(QW7CVA.stationary_pointwise he hu1 hbal u hu).1,
         (QW7CVA.stationary_pointwise he hu1 hbal u hu).2.2⟩

#check QW7CVATwin3.stationary_dropped_cap

end QW7CVATwin3

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
