import Mathlib

/-!
# LCK words, certified on the read values (integers in units of 1e-3)

Criteria ../FROZEN_CRITERIA.md sections 2, 3 and 5. Lean certifies that each word follows from the read numbers by the
frozen rule; it does not certify the numbers (they are in lck2.out, lck3.out).
-/

namespace LCKWords

/-- LCK2 rule: SEPARABLE iff |dS| / sigma_tot >= 2, in units of 1e-3. -/
def separable (ratio_milli : ℕ) : Bool := 2000 ≤ ratio_milli

/-- LCK2 canonical: largest |dS| / sigma_tot over the three CPL pairs and four samples is 0.301 (C0 vs C3, S2). -/
def lck2_canonical : List ℕ := [145, 265, 142, 121, 122, 223, 106, 98, 164, 301, 176, 142]
/-- LCK2 alt: largest is 0.117 (A0 vs A3, S2). -/
def lck2_alt : List ℕ := [50, 89, 20, 23, 34, 60, 11, 15, 67, 117, 29, 32]

theorem lck2_canonical_not_separable : lck2_canonical.all (fun r => !separable r) = true := by decide
theorem lck2_alt_not_separable : lck2_alt.all (fun r => !separable r) = true := by decide

/-- LCK3 rule on p in units of 1e-4: CONSISTENT iff p >= 0.05; INCONSISTENT iff p < 0.0027. -/
def consistent (p_tenthou : ℕ) : Bool := 500 ≤ p_tenthou
def inconsistent (p_tenthou : ℕ) : Bool := p_tenthou < 27

/-- LCK3 T-A, five data sets: p 0.3169 (canonical), 0.3171 (alt). -/
theorem lck3_canonical_consistent : consistent 3169 = true := by decide
theorem lck3_alt_consistent : consistent 3171 = true := by decide

/-- Synthesis rule: LOCK-PREDICTS-NEW needs a lock prediction separable from the fixed-Lambda law by some datum
    (and not already on record); none of LCK2's canonical pairs is separable, and on canonical C0 (the Lambda lock)
    is the fixed-Lambda law itself. -/
theorem no_separable_lock_prediction :
    (lck2_canonical ++ lck2_alt).any separable = false := by decide
-- Scope (added after the audit): this covers the within-footing pairs of rule 2.4 only. The footing contrast
-- (flat against a0 ~ H, at most 1.41 sigma_tot) is information and is not in this list.

#print axioms lck2_canonical_not_separable
#print axioms lck2_alt_not_separable
#print axioms lck3_canonical_consistent
#print axioms lck3_alt_consistent
#print axioms no_separable_lock_prediction

end LCKWords
