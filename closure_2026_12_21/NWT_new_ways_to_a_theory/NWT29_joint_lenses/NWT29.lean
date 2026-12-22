/-
NWT29: one cold profile on two stacks (CANDIDATES.md, nwt29_core.py). What is exact.
1. The larger of two excesses is at least any weighted mean of them, so a floor of the mean is a floor of the maximum.
2. Tangent plane: a quadratic with a non-negative second-order part lies above its tangent at any point (one-variable and abstract forms).
3. Corner rule: an expression linear in a level L on [lo, hi] is at least the smaller of its two end values; used once per lens bin for four bins.
4. Range rule: a floor on every part of a cover is a floor on the whole.
5. The level condition adds nothing: at L = <m,d>/<m,m> the term L^2 <m,m> - L <m,d> is 0, so any multiple of it may be added.
6. The printed floors against 0.
Lean certifies these statements, not the data, the response matrix or the floating-point floors. Says nothing about nature.  Build: compile.sh
-/
import Mathlib

namespace NWT29

theorem max_ge_mean {e1 e2 t f : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1) (hf : f ≤ t * e1 + (1 - t) * e2) : f ≤ max e1 e2 := by
  have a := mul_le_mul_of_nonneg_left (le_max_left e1 e2) h0
  have b := mul_le_mul_of_nonneg_left (le_max_right e1 e2) (by linarith : (0:ℝ) ≤ 1 - t)
  nlinarith

/-- q(z + h) = q(z) + (linear part in h) + Q(h) with Q(h) >= 0 -/
theorem tangent {V : Type*} [AddCommGroup V] (q lin Q : V → ℝ) (z : V) (hq : ∀ h, q (z + h) = q z + lin h + Q h) (hQ : ∀ h, 0 ≤ Q h) (x : V) :
    q z + lin (x - z) ≤ q x := by
  have := hq (x - z)
  rw [add_sub_cancel] at this
  linarith [hQ (x - z)]

theorem corner {a b L lo hi : ℝ} (h1 : lo ≤ L) (h2 : L ≤ hi) : min (a + b * lo) (a + b * hi) ≤ a + b * L := by
  rcases le_total 0 b with hb | hb
  · exact (min_le_left _ _).trans (by nlinarith [mul_le_mul_of_nonneg_left h1 hb])
  · exact (min_le_right _ _).trans (by nlinarith [mul_le_mul_of_nonpos_left h2 hb])

/-- four levels: some choice of ends is at or below the value inside -/
theorem corners4 (a : ℝ) (b L lo hi : Fin 4 → ℝ) (h1 : ∀ i, lo i ≤ L i) (h2 : ∀ i, L i ≤ hi i) :
    ∃ c : Fin 4 → ℝ, (∀ i, c i = lo i ∨ c i = hi i) ∧ a + ∑ i, b i * c i ≤ a + ∑ i, b i * L i := by
  refine ⟨fun i => if 0 ≤ b i then lo i else hi i, fun i => ?_, ?_⟩
  · by_cases h : 0 ≤ b i <;> simp [h]
  · have : ∑ i, b i * (if 0 ≤ b i then lo i else hi i) ≤ ∑ i, b i * L i := by
      refine Finset.sum_le_sum fun i _ => ?_
      by_cases h : 0 ≤ b i
      · simpa [h] using mul_le_mul_of_nonneg_left (h1 i) h
      · simpa [h] using mul_le_mul_of_nonpos_left (h2 i) (le_of_lt (not_le.mp h))
    linarith

/-- capped, non-negative steps: the least of a linear form is at least U times the smaller of 0 and the least gain -/
theorem capped_least {ι : Type*} (s : Finset ι) (x c : ι → ℝ) {U g : ℝ} (hx : ∀ i ∈ s, 0 ≤ x i) (hU : ∑ i ∈ s, x i ≤ U) (hc : ∀ i ∈ s, g ≤ c i) (hg : g ≤ 0) :
    U * g ≤ ∑ i ∈ s, c i * x i := by
  calc U * g ≤ (∑ i ∈ s, x i) * g := mul_le_mul_of_nonpos_right hU hg
    _ = ∑ i ∈ s, g * x i := by rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun i _ => mul_comm _ _
    _ ≤ ∑ i ∈ s, c i * x i := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hc i hi) (hx i hi)

theorem cover {X ι : Type*} (F : X → ℝ) (part : ι → Set X) (fl : ι → ℝ) (f : ℝ) (hc : ∀ x, ∃ i, x ∈ part i) (hp : ∀ i, ∀ x ∈ part i, fl i ≤ F x)
    (hf : ∀ i, f ≤ fl i) : ∀ x, f ≤ F x := fun x => by obtain ⟨i, hi⟩ := hc x; exact (hf i).trans (hp i x hi)

theorem level_term_zero {md mm : ℝ} (h : mm ≠ 0) (k : ℝ) : k * ((md / mm) ^ 2 * mm - md / mm * md) = 0 := by field_simp; ring

/-- printed: canonical floors at 0.30 and 0.15 dex, alt floor at 0.30 dex, above 0; alt's found value at 0.15 dex below 0 -/
theorem printed : (0:ℝ) < 10.402 ∧ (0:ℝ) < 4.996 ∧ (0:ℝ) < 1.902 ∧ (-2.167:ℝ) ≤ 0 := by norm_num

/-- without the sign on the second-order part the tangent is no floor -/
theorem tangent_needs_sign : ¬ ∀ z x : ℝ, -z ^ 2 + (-2 * z) * (x - z) ≤ -x ^ 2 := by intro H; have := H 0 1; norm_num at this

#print axioms max_ge_mean
#print axioms tangent
#print axioms corner
#print axioms corners4
#print axioms capped_least
#print axioms cover
#print axioms level_term_zero
#print axioms printed
#print axioms tangent_needs_sign

end NWT29
