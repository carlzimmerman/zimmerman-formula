import Mathlib.Tactic

namespace GravityResponse

/-- The characteristic polynomial of the normalized two-mode Jeans matrix. -/
def charPoly (u r d : ℝ) := u^2 - (1-d-(1+d)*r)*u-d

/-- The determinant is negative for positive tilt stiffness, independently of the
    nonnegative pressure response. Normalization is by the square of the gravity scale. -/
theorem determinant (r d : ℝ) :
    (1-r)*(-d*(1+r))-r*(d*r) = -d := by ring

theorem polynomial (u r d : ℝ) :
    (u-(1-r))*(u+d*(1+r))-r*(d*r) = charPoly u r d := by unfold charPoly; ring

/-- The positive eigenvalue forces the companion to be negative. -/
theorem signs {u v d : ℝ} (hu : 0 < u) (hd : 0 < d) (hp : u*v = -d) : v < 0 := by
  by_contra! h
  nlinarith [mul_nonneg hu.le h]

theorem refValues (r d : ℝ) :
    charPoly 1 r d = (1+d)*r ∧ charPoly (1-r) r d = -d*r^2 := by
  unfold charPoly
  constructor <;> ring

/-- One growing mode remains, between its bare Jeans value and its dust value. -/
theorem growingBounds {u v r d : ℝ} (hu : 0 < u) (hv : v < 0)
    (hr : 0 ≤ r) (hd : 0 ≤ d) (hs : u+v = 1-d-(1+d)*r) (hp : u*v = -d) :
    max 0 (1-r) ≤ u ∧ u ≤ 1 := by
  have factor : ∀ t : ℝ, (t-u)*(t-v) = charPoly t r d := by
    intro t
    unfold charPoly
    rw [← hs, ← neg_eq_iff_eq_neg.mpr hp]
    ring
  have hR := (factor (1-r)).trans (refValues r d).2
  have h1 := (factor 1).trans (refValues r d).1
  constructor
  · refine max_le hu.le ?_
    by_contra! h
    have hpos : 0 < (1-r-u)*(1-r-v) := mul_pos (by linarith) (by linarith)
    nlinarith [mul_nonneg hd (sq_nonneg r)]
  · by_contra! h
    have hneg : (1-u)*(1-v) < 0 := mul_neg_of_neg_of_pos (by linarith) (by linarith)
    nlinarith [mul_nonneg (show 0 ≤ 1+d by linarith) hr]

/-- At the bare Jeans crossing the root satisfies (u+d)^2=d+d^2. -/
theorem jeansCrossing {u d : ℝ} (h : charPoly u 1 d = 0) : (u+d)^2 = d+d^2 := by
  unfold charPoly at h
  nlinarith

#print axioms determinant
#print axioms polynomial
#print axioms signs
#print axioms refValues
#print axioms growingBounds
#print axioms jeansCrossing
end GravityResponse
