import Mathlib
/-! Wrong twins of NWT20.lean: every one must fail. -/
namespace NWT20M
-- the strength is left out of the expansion
theorem only_product (r b x f s : ℝ) (hs : s ≠ 0) : r + b + (f / s) * x = r + b + f * x := by
  field_simp
-- the speed-up is forgotten
theorem weight_kept (m sOut gOut sIn gIn : ℝ) (_hs : 0 < sIn) (hE : gIn = gOut) :
    m * sIn * gIn = m * sOut * gOut := by
  subst hE; field_simp
-- a smaller amount copies changing wells
theorem copy (f dN tN dO tO p : ℝ) (hN : dN = -tN + 3 * p) (hO : dO = -tO + 3 * p)
    (hd : f * dN = dO) (ht : f * tN = tO) : f = 1 := by
  subst hN; subst hO; subst ht; linarith
-- balance with the wrong sign
theorem left_behind (Mb Mc A : ℝ) (hA : 1 < A) (h : Mb + Mc = A * Mc) : Mc = Mb / (A + 1) := by
  have : A + 1 ≠ 0 := by linarith
  field_simp; linarith
end NWT20M
