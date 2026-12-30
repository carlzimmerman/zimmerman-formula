import CeilingGeneral

/-!
Deliberately false twin of the natural ceiling value. This file MUST NOT compile.
-/

namespace ErgoGravity

/-- False: the natural ceiling is `a0/b`, not `a0*b`. -/
theorem mutant_natural_ceiling_mul {a0 b : ℝ} (ha0 : 0 < a0) (hb : 0 < b) :
    CeilingValue (a0 * b) a0 b := by
  have h := ceilingValue_natural ha0 hb
  unfold CeilingValue at h ⊢
  exact h

end ErgoGravity
