import GravityFirstPrinciples

/-!
# The ceiling value of every member of the calm variational family

This module generalizes ERGO1's selection theorem. For every `b > 0`, the
non-negative calm root has strict ceiling `a0/b` and approaches it arbitrarily
closely. Thus `b = 1` is not a special algebraic accident: it is exactly the
member whose natural ceiling is `a0`. This file is an independent extension;
the physical ceiling principle remains a named premise.
-/

namespace ErgoGravity

/-- A strict ceiling `A` approached arbitrarily closely by the calm root. -/
def CeilingValue (A a0 b : ℝ) : Prop :=
  (∀ gN : ℝ, 0 ≤ gN → calmRoot a0 b gN < A) ∧
  (∀ ε : ℝ, 0 < ε → ∃ gN : ℝ, 0 ≤ gN ∧ A - ε < calmRoot a0 b gN)

/-- Every member of the family has its own natural ceiling `a0/b`. -/
theorem ceilingValue_natural {a0 b : ℝ} (ha0 : 0 < a0) (hb : 0 < b) :
    CeilingValue (a0 / b) a0 b := by
  constructor
  · intro gN hgN
    by_cases hg0 : gN = 0
    · rw [hg0, calmRoot_zero]
      exact div_pos ha0 hb
    · have hgpos : 0 < gN := lt_of_le_of_ne hgN (Ne.symm hg0)
      exact calmRoot_lt_inv_mul ha0 hb hgpos
  · intro ε hε
    let gN : ℝ := a0 ^ 2 / (b ^ 3 * ε) + a0 / b ^ 2
    have hgN : 0 < gN := by
      dsimp [gN]
      positivity
    refine ⟨gN, hgN.le, ?_⟩
    have hlow := inv_mul_lower_bound ha0 hb hgN
    have hden : 0 < a0 + b ^ 2 * gN := by positivity
    have hfrac : a0 / b - ε < a0 * b * gN / (a0 + b ^ 2 * gN) := by
      have hid : a0 / b - a0 * b * gN / (a0 + b ^ 2 * gN) =
          a0 ^ 2 / (b * (a0 + b ^ 2 * gN)) := by
        field_simp [hden.ne', hb.ne']
        <;> ring
      have hlt : a0 ^ 2 / (b * (a0 + b ^ 2 * gN)) < ε := by
        have hden2 : 0 < b * (a0 + b ^ 2 * gN) := by positivity
        apply (div_lt_iff₀ hden2).2
        dsimp [gN]
        field_simp [ha0.ne', hb.ne', hε.ne']
        <;> nlinarith
      linarith
    exact lt_trans hfrac hlow

/-- The ERGO1 ceiling is the `A = a0` member of the natural-ceiling family. -/
theorem ceiling_eq_natural_at_one {a0 : ℝ} (ha0 : 0 < a0) :
    CalmCeiling a0 1 ↔ CeilingValue (a0 / 1) a0 1 := by
  constructor
  · intro h
    simpa [CeilingValue, CalmCeiling] using h
  · intro h
    simpa [CeilingValue, CalmCeiling] using h

end ErgoGravity

#print axioms ErgoGravity.ceilingValue_natural
#print axioms ErgoGravity.ceiling_eq_natural_at_one