import Mathlib.Tactic

namespace FrameCone

/-- The quartic compact cutoff has a negative second derivative at s=1/5. -/
theorem cutoffControl : (20*(1/5:ℝ)^3 - 48*(1/5:ℝ)^2 + 36*(1/5:ℝ) - 8) = -64/25 := by norm_num

/-- For the replacement, the first derivative 1/(1+s)^2 never vanishes. -/
theorem positiveTiltSlope {s z g : ℝ} (hs : 0 ≤ s) (hz : 0 < z) (hg : 0 < g) :
    0 < z*g/(1+s)^2 := by positivity

/-- If f'−beta x is nondecreasing, one cannot lock two opposite orientations
    with a constant spatial penalty and causal time-only compensation. -/
theorem separableObstruction {x y beta fx fy : ℝ} (hx : x < 0) (hy : 0 < y)
    (hc : fx-beta*x ≤ fy-beta*y) (hn : 0 < x*(beta*x-fx)) : y*(beta*y-fy) < 0 := by
  have hf : beta*x < fx := by
    by_contra! h
    nlinarith [mul_nonpos_of_nonpos_of_nonneg hx.le (sub_nonneg.mpr h)]
  exact mul_neg_of_pos_of_neg hy (by linarith)

/-- In the invariant exterior the rank-one signature test follows from
    |P'|≤1 and 2zP''≥−1. -/
theorem exteriorSignature {a p u : ℝ} (ha : 0 ≤ a) (hA : a ≤ 1/20) (hp : -1 ≤ p)
    (hu : -1 ≤ u) : 0 < 1+a*p ∧ 0 < 1+a*(p+u) := by
  constructor <;> nlinarith [mul_nonneg ha (show 0 ≤ p+1 by linarith), mul_nonneg ha (show 0 ≤ u+1 by linarith)]

/-- The bounded corrections to the null Hessian cannot use up its convexity margin. -/
theorem nullCone {A D Q B : ℝ} (hA : 0 ≤ A) (hQ : 7/10 ≤ Q) (hB : |B| ≤ 500*D^2) :
    A*(Q*D^2 - B/10000) ≥ 0 := by
  apply mul_nonneg hA
  have h1 := (abs_le.mp hB).2
  nlinarith [mul_nonneg (show 0 ≤ Q-7/10 by linarith) (sq_nonneg D), sq_nonneg D]

/-- In a frame in which the invariant-band current is temporal, the time Hessian
    remains positive and the spatial quadratic form remains negative. -/
theorem signatureMargins {a T S p q : ℝ} (ha : 0 ≤ a) (hA : a ≤ 1/20)
    (ht : 2-2*a ≤ T) (hs : S ≤ -2+2*a) (hp : |p| ≤ 1750) (hq : |q| ≤ 64) :
    0 < T-a*p/10000 ∧ S-a*q/10000 < 0 := by
  have hp2 := (abs_le.mp hp).2
  have hq1 := (abs_le.mp hq).1
  constructor <;> nlinarith [mul_nonneg ha (show 0 ≤ 1750-p by linarith),mul_nonneg ha (show 0 ≤ 64+q by linarith)]

/-- The Hamiltonian in the prescribed unit-frame rest coordinates has a positive lower bound. -/
theorem energyMargin {E X c a : ℝ} (hx : 0 ≤ X) (ha : 0 ≤ a) (hA : a ≤ 1/20)
    (hc : 9/10 ≤ c) (he : (1-3*a-32*a/10000)*X+c-a-a/10000 ≤ E) : 0 < E := by
  have h : 0 ≤ 1-3*a-32*a/10000 := by linarith
  nlinarith [mul_nonneg h hx]

#print axioms cutoffControl
#print axioms positiveTiltSlope
#print axioms separableObstruction
#print axioms exteriorSignature
#print axioms nullCone
#print axioms signatureMargins
#print axioms energyMargin
end FrameCone
