/-
SMR1 -- the radius arithmetic of G10c at the HI size-mass radius, certified.

The grader's q at an outer radius R is  q(R) = q3 * (3 rh / R)^2,  where q3 is the
committed q at the record's radius 3 rh.  This file proves, for positive reals:
  (1) q(3 rh) = q3: the record convention is returned exactly (the controls K1 / MUTATE);
  (2) at R = 3 R_HI, q = q3 * (rh / R_HI)^2 (route P), and at R = c R_HI the
      like-for-like route gives q = q3 * (3 rh / (c R_HI))^2;
  (3) a multiplicative radius shift R -> R * s divides q by s^2, so a 0.06 dex radius
      scatter is a 0.12 dex q scatter (s = 10^0.06; stated as the s^2 law);
  (4) moving from 3 R_HI to c R_HI with c < 3 raises q by (3/c)^2 > 1: grading the
      HUDs at the radius where SPARC is graded (c = 0.923) raises every q by > 10x;
  (5) the Wang+2016 radius is half the diameter (R = D/2) and q at 3 R_HI written with
      D is q3 * (2 rh / D)^2;
  (6) the lane's word logic (FROZEN_CRITERIA section 5), evaluated on the printed
      integers (feasible counts; passing draws out of 300).

It does not check the data, the grid scan or the physics of the band-pass.  A green
build means the arithmetic and the word bookkeeping are right, nothing more.
No gate word changes; kappa = 1/2 and 5.41 FITTED.  Zero sorry; axiom audit at the foot.
-/

import Mathlib

namespace SMR1

noncomputable def qR (q3 rh R : ℝ) : ℝ := q3 * (3 * rh / R) ^ 2

theorem q_record (q3 rh : ℝ) (hrh : 0 < rh) : qR q3 rh (3 * rh) = q3 := by
  unfold qR
  have : (3 * rh) / (3 * rh) = 1 := div_self (by positivity)
  rw [this]; ring

theorem q_routeP (q3 rh RHI : ℝ) (hR : 0 < RHI) :
    qR q3 rh (3 * RHI) = q3 * (rh / RHI) ^ 2 := by
  unfold qR
  have h3 : (3 : ℝ) ≠ 0 := by norm_num
  have hR' : RHI ≠ 0 := ne_of_gt hR
  field_simp

theorem q_shift (q3 rh R s : ℝ) (hR : 0 < R) (hs : 0 < s) :
    qR q3 rh (R * s) = qR q3 rh R / s ^ 2 := by
  unfold qR
  have hR' : R ≠ 0 := ne_of_gt hR
  have hs' : s ≠ 0 := ne_of_gt hs
  field_simp

theorem q_like_for_like_raises (q3 rh RHI c : ℝ) (hq : 0 < q3) (hrh : 0 < rh)
    (hR : 0 < RHI) (hc : 0 < c) (hc3 : c < 3) :
    qR q3 rh (3 * RHI) < qR q3 rh (c * RHI) := by
  unfold qR
  have hA : 0 < 3 * rh / (3 * RHI) := by positivity
  have hlt : 3 * rh / (3 * RHI) < 3 * rh / (c * RHI) := by
    apply div_lt_div_of_pos_left (by positivity) (by positivity)
    nlinarith
  have : (3 * rh / (3 * RHI)) ^ 2 < (3 * rh / (c * RHI)) ^ 2 := by
    exact pow_lt_pow_left₀ hlt hA.le (by norm_num)
  nlinarith

/-- c_S = 0.923 (K6): the like-for-like q is (3/0.923)^2 > 10 times route P's. -/
theorem like_for_like_factor : (10 : ℝ) < (3 / (923 / 1000)) ^ 2 := by norm_num

theorem q_diameter (q3 rh D : ℝ) (hD : 0 < D) :
    qR q3 rh (3 * (D / 2)) = q3 * (2 * rh / D) ^ 2 := by
  unfold qR
  have hD' : D ≠ 0 := ne_of_gt hD
  field_simp

/-- The frozen word logic (FROZEN_CRITERIA section 5): N = 300 draws;
    PASSES iff feasible >= 1 and pass/N >= 0.84; FAILS iff feasible = 0 and pass/N <= 0.16. -/
inductive Word | passes | fails | undecided deriving DecidableEq, Repr

def word (feas pass N : Nat) : Word :=
  if 1 ≤ feas ∧ 84 * N ≤ 100 * pass then Word.passes
  else if feas = 0 ∧ 100 * pass ≤ 16 * N then Word.fails
  else Word.undecided

/-- The printed integers of smr1.out (feasible count, MC-R passing draws of 300). -/
theorem P_canonical : word 3043 300 300 = Word.passes := by decide
theorem P_alt       : word 2934 300 300 = Word.passes := by decide
theorem L_canonical : word 0 0 300 = Word.fails := by decide
theorem L_alt       : word 0 0 300 = Word.fails := by decide
/-- ROBUST tag: MC-Q passing draws 199 and 195 of 300 are at least half. -/
theorem P_robust : 2 * 199 ≥ 300 ∧ 2 * 195 ≥ 300 := by decide

end SMR1

#print axioms SMR1.q_record
#print axioms SMR1.q_routeP
#print axioms SMR1.q_shift
#print axioms SMR1.q_like_for_like_raises
#print axioms SMR1.like_for_like_factor
#print axioms SMR1.q_diameter
#print axioms SMR1.P_canonical
#print axioms SMR1.L_canonical
