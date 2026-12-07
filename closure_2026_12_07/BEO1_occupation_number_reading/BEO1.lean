import Mathlib

/-!
# BEO1: the occupation-number reading of the law's boost (Part A certificate)

n(t) = 1 / (t - 1) with t = e^x is the occupation number of a field mode at energy over temperature x.
* `I1_rational`, `I1_exp`: 1 / (1 - e^{-x}) = 1 + 1 / (e^x - 1) (the exponential nu).
* `I2_rational`: 1 + 1/(t - 1) = 1/2 + (1/2) (t + 1)/(t - 1) (the coth form, coth(x/2) = (t+1)/(t-1)).
* `I3_geometric`: sum_k (e^{-x})^k = 1 / (1 - e^{-x}) for x > 0.
* `saturation`: for t >= 1 and 0 <= z < 1, 1 + z/(t - z) <= 1/(1 - z).
* `I0_core`: the record's law. With u > 0, w >= 0, w^2 = 1 + u^2 (w = sqrt(1 + u^2), u = sqrt(y)/2):
  (u + w)/(2u) = 1 + 1/((u + w)^2 - 1); and (u + w)/(2u) = 1/2 + sqrt(1/4 + 1/y) is `I0_law`.
Identities only; no physics is derived here. Adopts nothing.
-/

theorem I1_rational (t : ℝ) (ht : 1 < t) : 1 / (1 - 1 / t) = 1 + 1 / (t - 1) := by
  have h0 : t ≠ 0 := by linarith
  have h1 : t - 1 ≠ 0 := by linarith
  have h2 : 1 - 1 / t = (t - 1) / t := by field_simp
  rw [h2]
  field_simp
  ring

theorem I1_exp (x : ℝ) (hx : 0 < x) :
    1 / (1 - Real.exp (-x)) = 1 + 1 / (Real.exp x - 1) := by
  have ht : 1 < Real.exp x := by
    have := Real.add_one_le_exp x
    linarith
  rw [Real.exp_neg, ← one_div]
  exact I1_rational (Real.exp x) ht

theorem I2_rational (t : ℝ) (ht : 1 < t) :
    1 + 1 / (t - 1) = 1 / 2 + (1 / 2) * ((t + 1) / (t - 1)) := by
  have h1 : t - 1 ≠ 0 := by linarith
  field_simp
  ring

theorem I3_geometric (x : ℝ) (hx : 0 < x) :
    ∑' k : ℕ, (Real.exp (-x)) ^ k = 1 / (1 - Real.exp (-x)) := by
  have h0 : 0 ≤ Real.exp (-x) := (Real.exp_pos _).le
  have h1 : Real.exp (-x) < 1 := by
    have := Real.exp_lt_exp.mpr (show -x < 0 by linarith)
    simpa using this
  rw [tsum_geometric_of_lt_one h0 h1, one_div]

theorem saturation (t z : ℝ) (ht : 1 ≤ t) (hz0 : 0 ≤ z) (hz1 : z < 1) :
    1 + z / (t - z) ≤ 1 / (1 - z) := by
  have hpos : 0 < t - z := by linarith
  have hpos2 : 0 < 1 - z := by linarith
  have e : 1 + z / (t - z) = t / (t - z) := by
    field_simp
    ring
  rw [e, div_le_div_iff₀ hpos hpos2]
  nlinarith

theorem I0_core (u w : ℝ) (hu : 0 < u) (hw : 0 ≤ w) (hw2 : w ^ 2 = 1 + u ^ 2) :
    (u + w) / (2 * u) = 1 + 1 / ((u + w) ^ 2 - 1) := by
  have hs : 0 < u + w := by linarith
  have hd : (u + w) ^ 2 - 1 = 2 * u * (u + w) := by nlinarith
  rw [hd]
  have h1 : (2 * u) ≠ 0 := by positivity
  have h2 : 2 * u * (u + w) ≠ 0 := by positivity
  field_simp
  nlinarith [hd]

theorem I0_law (u : ℝ) (hu : 0 < u) :
    1 / 2 + Real.sqrt (1 / 4 + 1 / (4 * u ^ 2)) = (u + Real.sqrt (1 + u ^ 2)) / (2 * u) := by
  have h4 : (1 : ℝ) / 4 + 1 / (4 * u ^ 2) = (1 + u ^ 2) / (2 * u) ^ 2 := by
    field_simp
    ring
  rw [h4, Real.sqrt_div' _ (by positivity : (0:ℝ) ≤ (2 * u) ^ 2), Real.sqrt_sq (by positivity : (0:ℝ) ≤ 2 * u)]
  field_simp
