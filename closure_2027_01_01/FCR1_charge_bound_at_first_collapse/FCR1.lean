/-
FCR1: the charge rule's two ends, proved for every mass and radius.
The pull at radius R with ordinary mass Mb and charge min(Q, need) lies between Newton (Q = 0)
and the law (Q at least the need); it grows with Q; and matter that brings no charge lowers
the charge per ordinary mass. Information only; adopts nothing.
-/
import Mathlib

namespace FCR1

/-- mass that pulls inside R: ordinary mass plus charge, the charge capped at what the law needs there -/
noncomputable def pulling (Mb Q need : ℝ) : ℝ := Mb + min Q need

/-- with no charge the body is Newtonian -/
theorem no_charge_is_newton (Mb need : ℝ) (hn : 0 ≤ need) : pulling Mb 0 need = Mb := by
  unfold pulling; rw [min_eq_left hn]; ring

/-- with charge at least the need the body follows the law -/
theorem enough_charge_is_law (Mb Q need : ℝ) (h : need ≤ Q) : pulling Mb Q need = Mb + need := by
  unfold pulling; rw [min_eq_right h]

/-- any charge in between gives a pull between Newton and the law -/
theorem between (Mb Q need : ℝ) (hQ : 0 ≤ Q) (hn : 0 ≤ need) :
    Mb ≤ pulling Mb Q need ∧ pulling Mb Q need ≤ Mb + need := by
  unfold pulling
  exact ⟨by linarith [le_min hQ hn], by linarith [min_le_right Q need]⟩

/-- more charge never pulls less -/
theorem monotone_in_charge (Mb need Q1 Q2 : ℝ) (h : Q1 ≤ Q2) :
    pulling Mb Q1 need ≤ pulling Mb Q2 need := by
  unfold pulling; linarith [min_le_min_right need h]

/-- matter A that joins without charge lowers charge per ordinary mass: 5.41 P / (k P + A) -/
theorem joining_dilutes (c P m A : ℝ) (hc : 0 < c) (hP : 0 < P) (hm : 0 < m) (hA : 0 ≤ A) :
    c * P / (m + A) ≤ c * P / m := by
  apply div_le_div_of_nonneg_left (by positivity) hm (by linarith)

end FCR1
