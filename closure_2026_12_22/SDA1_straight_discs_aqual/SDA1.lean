/- SDA1: the exact algebra behind the three checks. Certifies algebra only: no number, no data, no label, no physics.
   Rings: x'' + w^2 x = w^2 g for each mode; the bend is a weighted mean of the modes. -/
import Mathlib

namespace SDA1

/-- a pull growing as exp(t/T) is followed at the constant share r = w^2/(w^2 + 1/T^2): r exp(t/T) solves x'' + w^2 x = w^2 g -/
theorem growing_share_solves (w T : ℝ) (hw : 0 < w) (hT : 0 < T) :
    (w ^ 2 / (w ^ 2 + 1 / T ^ 2)) * (1 / T ^ 2) + w ^ 2 * (w ^ 2 / (w ^ 2 + 1 / T ^ 2)) = w ^ 2 := by
  have h : w ^ 2 + 1 / T ^ 2 ≠ 0 := by positivity
  field_simp
  ring

/-- that share lies strictly between 0 and 1: a growing pull never turns the bend round and never overshoots it -/
theorem growing_share_between (w T : ℝ) (hw : 0 < w) (hT : 0 < T) :
    0 < w ^ 2 / (w ^ 2 + 1 / T ^ 2) ∧ w ^ 2 / (w ^ 2 + 1 / T ^ 2) < 1 := by
  have h : 0 < w ^ 2 + 1 / T ^ 2 := by positivity
  refine ⟨by positivity, ?_⟩
  rw [div_lt_one h]
  have : 0 < 1 / T ^ 2 := by positivity
  linarith

/-- modes with weights c_k >= 0 of sum 1 keep the whole bend between the smallest share and 1 -/
theorem weighted_share {ι : Type*} (s : Finset ι) (c r : ι → ℝ) (lo : ℝ)
    (hc : ∀ i ∈ s, 0 ≤ c i) (h1 : ∑ i ∈ s, c i = 1) (hlo : ∀ i ∈ s, lo ≤ r i) (hhi : ∀ i ∈ s, r i ≤ 1) :
    lo ≤ ∑ i ∈ s, c i * r i ∧ ∑ i ∈ s, c i * r i ≤ 1 := by
  constructor
  · calc lo = ∑ i ∈ s, c i * lo := by rw [← Finset.sum_mul, h1, one_mul]
      _ ≤ ∑ i ∈ s, c i * r i := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hlo i hi) (hc i hi)
  · calc ∑ i ∈ s, c i * r i ≤ ∑ i ∈ s, c i * 1 := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hhi i hi) (hc i hi)
      _ = 1 := by simp [h1]

/-- CLF4's fall a = g - p M_t/(M_b + M_t) is the full pull when there is no held charge -/
theorem fall_without_charge (g p Mb : ℝ) : g - p * 0 / (Mb + 0) = g := by simp

/-- and falls short of it as soon as there is some -/
theorem fall_with_charge (g p Mb Mt : ℝ) (hp : 0 < p) (hb : 0 < Mb) (ht : 0 < Mt) : g - p * Mt / (Mb + Mt) < g := by
  have : 0 < p * Mt / (Mb + Mt) := by positivity
  linarith

/-- simple curve mu = x/(1+x): d(x mu)/dx = mu (1 + L) with L = 1/(1+x) -/
theorem simple_radial (x : ℝ) (hx : 0 < x) :
    HasDerivAt (fun t : ℝ => t * (t / (1 + t))) (x / (1 + x) * (1 + 1 / (1 + x))) x := by
  have h : (1 + x) ≠ 0 := by positivity
  have h1 : HasDerivAt (fun t : ℝ => 1 + t) 1 x := by simpa using (hasDerivAt_id x).const_add 1
  have h2 := (hasDerivAt_id x).mul ((hasDerivAt_id x).div h1 h)
  refine h2.congr_deriv ?_
  simp only [id, Pi.div_apply]
  field_simp
  ring

/-- the sideways stiffness mu is below the radial one mu (1 + L): this is why an outside pull is not even across a disc -/
theorem uneven (mu L : ℝ) (hm : 0 < mu) (hL : 0 < L) : mu < mu * (1 + L) := by nlinarith

/-- two lone masses in the weak limit attract: (M1+M2)^(3/2) > M1^(3/2) + M2^(3/2), written with roots a^2 = M1, b^2 = M2, c^2 = a^2 + b^2 -/
theorem two_body_attracts (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (h : c ^ 2 = a ^ 2 + b ^ 2) :
    a ^ 3 + b ^ 3 < c ^ 3 := by
  have hac : a < c := by nlinarith [sq_nonneg (a - c), pow_pos hb 2]
  have hbc : b < c := by nlinarith [sq_nonneg (b - c), pow_pos ha 2]
  have h3 : c ^ 3 = a ^ 2 * c + b ^ 2 * c := by
    have : c ^ 3 = c ^ 2 * c := by ring
    rw [this, h]; ring
  have e1 : a ^ 3 < a ^ 2 * c := by
    have : a ^ 3 = a ^ 2 * a := by ring
    rw [this]; exact mul_lt_mul_of_pos_left hac (by positivity)
  have e2 : b ^ 3 < b ^ 2 * c := by
    have : b ^ 3 = b ^ 2 * b := by ring
    rw [this]; exact mul_lt_mul_of_pos_left hbc (by positivity)
  linarith

end SDA1

#print axioms SDA1.growing_share_solves
#print axioms SDA1.growing_share_between
#print axioms SDA1.weighted_share
#print axioms SDA1.fall_without_charge
#print axioms SDA1.fall_with_charge
#print axioms SDA1.simple_radial
#print axioms SDA1.uneven
#print axioms SDA1.two_body_attracts
