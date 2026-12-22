import Mathlib

/-!
# NWT19: exact parts of the relational (Machian) lane

Certified: algebra and calculus that follow from the definitions. Not certified: that any of these theories describes nature, anything about data,
and the Euler-Lagrange step behind `f` (checked by symbolic algebra in nwt19.py).
-/

open Finset Real

namespace NWT19

/-- T1. The sum over pairs of relative speeds is the kinetic energy less that of the common motion (one component; every pair is counted twice). -/
theorem pair_kinetic {n : ℕ} (m v : Fin n → ℝ) :
    ∑ i, ∑ j, m i * m j * (v i - v j) ^ 2 = 2 * ((∑ i, m i) * (∑ i, m i * v i ^ 2) - (∑ i, m i * v i) ^ 2) := by
  have h : ∀ i j, m i * m j * (v i - v j) ^ 2 = (m i * v i ^ 2) * m j + m i * (m j * v j ^ 2) - 2 * ((m i * v i) * (m j * v j)) := by
    intro i j; ring
  simp only [h, sum_sub_distrib, sum_add_distrib, ← mul_sum, ← sum_mul]
  ring

/-- T1 and T4 hold no scale of acceleration: with an inertia `I` that does not depend on the pull, twice the source gives twice the pull. -/
theorem no_scale (I g gN : ℝ) (h : I * g = gN) : I * (2 * g) = 2 * gN := by linarith

/-- The law does not have that property at any strength. -/
theorem law_not_linear (a0 g gN : ℝ) (ha : 0 < a0) (hg : 0 < g) (h : g ^ 2 / (a0 + g) = gN) : (2 * g) ^ 2 / (a0 + 2 * g) ≠ 2 * gN := by
  subst h; intro h
  have h1 : a0 + g ≠ 0 := by positivity
  have h2 : a0 + 2 * g ≠ 0 := by positivity
  field_simp at h
  nlinarith [mul_pos ha hg]

/-- The law leaves the extra pull `a0 g/(a0+g)` on every body, so at least half of `a0` on any body pulled harder than `a0`. -/
theorem tail (a0 g gN : ℝ) (ha : 0 < a0) (hg : a0 ≤ g) (h : g ^ 2 / (a0 + g) = gN) : g - gN = a0 * g / (a0 + g) ∧ a0 / 2 ≤ g - gN := by
  have hp : 0 < a0 + g := by linarith
  have e : g - gN = a0 * g / (a0 + g) := by rw [← h]; field_simp; ring
  refine ⟨e, ?_⟩
  rw [e, div_le_div_iff₀ (by norm_num) hp]; nlinarith

/-- T3. Any mix of distances leaves at least the missing inertia of a single distance equal to the mean: spreading the matter makes step 1 worse. -/
theorem mix_worse {n : ℕ} (p r : Fin n → ℝ) (g k : ℝ) (hp : ∀ i, 0 ≤ p i) (hs : ∑ i, p i = 1) (hr : ∀ i, 0 ≤ r i) (hg : 0 < g) (hk : 0 < k) :
    k / (g * (∑ i, p i * r i) + k) ≤ ∑ i, p i * (k / (g * r i + k)) := by
  set R := ∑ i, p i * r i with hR
  have hR0 : 0 ≤ R := sum_nonneg fun i _ => mul_nonneg (hp i) (hr i)
  have hm : 0 < g * R + k := by positivity
  have t : ∀ i, p i * (k * (2 / (g * R + k) - (g * r i + k) / (g * R + k) ^ 2)) ≤ p i * (k / (g * r i + k)) := by
    intro i
    refine mul_le_mul_of_nonneg_left ?_ (hp i)
    have hu : 0 < g * r i + k := by have := mul_nonneg hg.le (hr i); linarith
    have : k / (g * r i + k) - k * (2 / (g * R + k) - (g * r i + k) / (g * R + k) ^ 2) = k * (g * R + k - (g * r i + k)) ^ 2 / ((g * r i + k) * (g * R + k) ^ 2) := by
      field_simp; ring
    have h0 : 0 ≤ k * (g * R + k - (g * r i + k)) ^ 2 / ((g * r i + k) * (g * R + k) ^ 2) := by positivity
    linarith
  have s : ∑ i, p i * (k * (2 / (g * R + k) - (g * r i + k) / (g * R + k) ^ 2)) = k / (g * R + k) := by
    have e : ∀ i, p i * (k * (2 / (g * R + k) - (g * r i + k) / (g * R + k) ^ 2)) = p i * (k * (2 / (g * R + k) - k / (g * R + k) ^ 2)) - (p i * r i) * (k * g / (g * R + k) ^ 2) := by
      intro i; ring
    simp only [e, sum_sub_distrib, ← sum_mul, hs, ← hR]
    field_simp; ring
  calc k / (g * R + k) = _ := s.symm
    _ ≤ _ := sum_le_sum fun i _ => t i

/-- T3 and T5 with no number put in: the scale `c^2/<r>` cannot be smaller than `c^2/R` if all matter lies within `R`. -/
theorem scale_floor {n : ℕ} (p r : Fin n → ℝ) (c R : ℝ) (hp : ∀ i, 0 ≤ p i) (hs : ∑ i, p i = 1) (hr : ∀ i, r i ≤ R) (hpos : 0 < ∑ i, p i * r i) :
    c ^ 2 / R ≤ c ^ 2 / ∑ i, p i * r i := by
  have h : ∑ i, p i * r i ≤ R := by
    calc ∑ i, p i * r i ≤ ∑ i, p i * R := sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hr i) (hp i)
      _ = R := by rw [← sum_mul, hs, one_mul]
  exact div_le_div_of_nonneg_left (sq_nonneg c) hpos h

/-- T2. `F(x) = x^2 f(x) = x^2 - 2x + 2 log(1+x)` has `F' = 2 x mu(x)` with the law's `mu`, which is `f + x f'/2 = mu`. -/
theorem weight_solves (x : ℝ) (hx : 0 < x) : HasDerivAt (fun x => x ^ 2 - 2 * x + 2 * log (1 + x)) (2 * x * (x / (1 + x))) x := by
  have h1 : (1 + x) ≠ 0 := by positivity
  have a1 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * x) x := by simpa using hasDerivAt_pow 2 x
  have a2 : HasDerivAt (fun x : ℝ => 2 * x) 2 x := by simpa using (hasDerivAt_id x).const_mul (2 : ℝ)
  have a3 : HasDerivAt (fun x : ℝ => 1 + x) 1 x := by simpa using (hasDerivAt_id x).const_add (1 : ℝ)
  exact ((a1.sub a2).add ((a3.log h1).const_mul 2)).congr_deriv (by field_simp; ring)

/-- T3R. If the shared pull `A` changes, the strength of gravity inside the ball, `1/mu(A)`, drifts by `-(1 - mu)` times the drift of `A`. -/
theorem drift (A : ℝ → ℝ) (A' a0 t : ℝ) (ha : 0 < a0) (hA : 0 < A t) (h : HasDerivAt A A' t) :
    HasDerivAt (fun s => log ((a0 + A s) / A s)) (-(a0 / (a0 + A t)) * (A' / A t)) t := by
  have h1 : a0 + A t ≠ 0 := by positivity
  have h2 : (a0 + A t) / A t ≠ 0 := by positivity
  have h3 : HasDerivAt (fun s => (a0 + A s) / A s) ((A' * A t - (a0 + A t) * A') / A t ^ 2) t := (h.const_add a0).div h hA.ne'
  have h4 : A t ≠ 0 := hA.ne'
  exact (h3.log h2).congr_deriv (by field_simp; ring)

end NWT19

#print axioms NWT19.pair_kinetic
#print axioms NWT19.no_scale
#print axioms NWT19.law_not_linear
#print axioms NWT19.tail
#print axioms NWT19.mix_worse
#print axioms NWT19.scale_floor
#print axioms NWT19.weight_solves
#print axioms NWT19.drift
