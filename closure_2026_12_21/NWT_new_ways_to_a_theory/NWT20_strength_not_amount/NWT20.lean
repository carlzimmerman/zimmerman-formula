import Mathlib
/-! NWT20: what is exact about "5.41 as a strength". kappa = 1/2, 5.41 and L* FITTED. Information only. -/
namespace NWT20

/-- Branch A: if the strength s counts in every gravity equation, the expansion included, only the product s * f appears. -/
theorem only_product (r b x f s : ℝ) (hs : s ≠ 0) : r + b + s * (f / s) * x = r + b + f * x := by
  field_simp

/-- Branch A with a strength that differs from place to place: the conserved energy m * s * gamma is what gravitates, so the weight that
arrives equals the weight that left, whatever s is inside. -/
theorem weight_kept (m sOut gOut sIn gIn : ℝ) (_hs : 0 < sIn) (hE : gIn = sOut * gOut / sIn) :
    m * sIn * gIn = m * sOut * gOut := by
  subst hE; field_simp

/-- Branch B: continuity for the lumps is d' = -t + 3 p' for any force. If a smaller amount f copies the full amount's wells
(same density and momentum sources), then the wells do not change in time, or f = 1. The force is arbitrary: it does not appear. -/
theorem copy_needs_still_wells (f dN tN dO tO p : ℝ) (hN : dN = -tN + 3 * p) (hO : dO = -tO + 3 * p)
    (hd : f * dN = dO) (ht : f * tN = tO) : f = 1 ∨ p = 0 := by
  have h : (f - 1) * p = 0 := by
    subst hN; subst hO; subst ht; linarith
  rcases mul_eq_zero.mp h with h | h
  · left; linarith
  · right; exact h

/-- One scalar carrier: the cross pull squared is the product of the self pulls, so a baryon-baryon limit limits the cross pull. -/
theorem one_carrier (qc qb e : ℝ) (h : qb * qb ≤ e) : (qc * qb) ^ 2 ≤ (qc * qc) * e := by
  nlinarith [mul_self_nonneg qc, mul_le_mul_of_nonneg_left h (mul_self_nonneg qc)]

/-- Branch C1: static balance of cold that repels itself with strength A leaves M_b / (A - 1) of it. -/
theorem left_behind (Mb Mc A : ℝ) (hA : 1 < A) (h : Mb + Mc = A * Mc) : Mc = Mb / (A - 1) := by
  have : A - 1 ≠ 0 := by linarith
  field_simp; linarith

#print axioms only_product
#print axioms weight_kept
#print axioms copy_needs_still_wells
#print axioms one_carrier
#print axioms left_behind
end NWT20
