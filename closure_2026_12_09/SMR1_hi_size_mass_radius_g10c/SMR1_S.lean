/-
SMR1 part S -- the symmetric convention, certified arithmetic.

SPARC's q at a new radius is the committed q at its grading radius R_S scaled as a point
mass: q(R) = qS * (R_S / R)^2.  This file proves, for positive reals:
  (1) q(R_S) = qS (the record radius is returned exactly: the MUTATE path);
  (2) at R_S = c * RHI, q(3 RHI) = qS * (c/3)^2;
  (3) the HUD side moved from c R_HI to 3 R_HI scales by the same (c/3)^2: moving BOTH
      samples to 3 R_HI multiplies every q by one common factor, so the ratio of a HUD q to
      a SPARC q at the like-for-like radius is preserved -- the symmetric convention cannot
      by itself separate the two samples that the like-for-like convention does not;
  (4) the frozen word logic on the printed integers (feasible 0, 0 of 300 draws -> FAILS).
It checks no data and no grid scan.  No gate word changes; kappa = 1/2 and 5.41 FITTED.
-/

import Mathlib

namespace SMR1S

noncomputable def qS (q RS R : ℝ) : ℝ := q * (RS / R) ^ 2

theorem q_at_record (q RS : ℝ) (h : 0 < RS) : qS q RS RS = q := by
  unfold qS; rw [div_self (ne_of_gt h)]; ring

theorem q_sym_sparc (q c RHI : ℝ) (hc : 0 < c) (hR : 0 < RHI) :
    qS q (c * RHI) (3 * RHI) = q * (c / 3) ^ 2 := by
  unfold qS
  have hR' : RHI ≠ 0 := ne_of_gt hR
  field_simp

/-- A HUD q at c R_HI moved to 3 R_HI scales by the same (c/3)^2. -/
theorem q_sym_hud (qc c RHI : ℝ) (hc : 0 < c) (hR : 0 < RHI) :
    qS qc (c * RHI) (3 * RHI) = qc * (c / 3) ^ 2 := q_sym_sparc qc c RHI hc hR

/-- The ratio of the two samples' q is unchanged by the common move. -/
theorem ratio_preserved (qh qs c : ℝ) (hc : 0 < c) (hs : 0 < qs) :
    (qh * (c / 3) ^ 2) / (qs * (c / 3) ^ 2) = qh / qs := by
  have : (c / 3) ^ 2 ≠ 0 := by positivity
  field_simp

inductive Word | passes | fails | undecided deriving DecidableEq, Repr

def word (feas pass N : Nat) : Word :=
  if 1 ≤ feas ∧ 84 * N ≤ 100 * pass then Word.passes
  else if feas = 0 ∧ 100 * pass ≤ 16 * N then Word.fails
  else Word.undecided

/-- smr1s.out: symmetric primary, feasible 0 and 0/300 draws, both footings. -/
theorem sym_canonical : word 0 0 300 = Word.fails := by decide
theorem sym_alt       : word 0 0 300 = Word.fails := by decide
/-- SPARC alone still passes at 3 RHI: 300 of 300 radius draws keep a SPARC-feasible point. -/
theorem sparc_ok : 84 * 300 ≤ 100 * 300 := by decide

end SMR1S

#print axioms SMR1S.q_at_record
#print axioms SMR1S.q_sym_sparc
#print axioms SMR1S.ratio_preserved
#print axioms SMR1S.sym_canonical
