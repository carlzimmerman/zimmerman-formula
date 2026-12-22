import Mathlib

/-! NWT25, the core of the proofs.
(a) `log_not_algebraic`: no polynomial relation, however long, ties x and ln x; `law_not_algebraic` puts it in the law's form.
(b) `power_order`: a finite sum of real powers whose low-field order is 3 cannot have high-field order 2.
(c) `cube_invariant`, `only_the_cube`: weight counting under a stretch of the slices.
Information only; kappa = 1/2, 5.41 and L* FITTED. -/

open Polynomial Filter Topology

namespace NWT25

/-- In t = ln x: `Σ_{i ≤ n} C_i(t) e^{i t}` with top coefficient `C_n ≠ 0` is nonzero somewhere beyond every bound. -/
theorem exp_poly_ne_zero (n : ℕ) (C : ℕ → ℝ[X]) (hC : C n ≠ 0) (T : ℝ) :
    ∃ t > T, ∑ i ∈ Finset.range (n + 1), (C i).eval t * Real.exp t ^ i ≠ 0 := by
  by_contra h
  push Not at h
  have hsmall : ∀ i ∈ Finset.range n,
      Tendsto (fun t => (C i).eval t * Real.exp t ^ i / Real.exp t ^ n) atTop (𝓝 0) := by
    intro i hi
    have hin : i < n := Finset.mem_range.mp hi
    have h1 : Tendsto (fun t => (C i).eval t / Real.exp t) atTop (𝓝 0) :=
      Polynomial.tendsto_div_exp_atTop (C i)
    have h2 : ∀ᶠ t : ℝ in atTop,
        ‖(C i).eval t * Real.exp t ^ i / Real.exp t ^ n‖ ≤ ‖(C i).eval t / Real.exp t‖ := by
      filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
      have he : 1 ≤ Real.exp t := Real.one_le_exp ht
      have hp : (0 : ℝ) < Real.exp t := Real.exp_pos t
      rw [mul_div_assoc, norm_mul, norm_div, norm_div, div_eq_mul_inv ‖(C i).eval t‖]
      apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
      rw [Real.norm_of_nonneg (pow_nonneg hp.le i), Real.norm_of_nonneg (pow_nonneg hp.le n), Real.norm_of_nonneg hp.le,
        div_le_iff₀ (by positivity), inv_mul_eq_div, le_div_iff₀ hp, ← pow_succ]
      exact pow_le_pow_right₀ he hin
    exact squeeze_zero_norm' h2 (tendsto_zero_iff_norm_tendsto_zero.mp h1)
  have hsum := tendsto_finsetSum (Finset.range n) hsmall
  simp only [Finset.sum_const_zero] at hsum
  have htop : Tendsto (fun t => (C n).eval t) atTop (𝓝 0) := by
    have hneg := hsum.neg
    rw [neg_zero] at hneg
    refine hneg.congr' ?_
    filter_upwards [eventually_gt_atTop T] with t ht
    have h0 := h t ht
    rw [Finset.sum_range_succ] at h0
    have hp : (Real.exp t ^ n) ≠ 0 := by positivity
    rw [← Finset.sum_div]
    field_simp
    linarith
  rw [Polynomial.tendsto_nhds_iff] at htop
  exact hC (Polynomial.leadingCoeff_eq_zero.mp htop.1)

/-- **ln is not algebraic.** -/
theorem log_not_algebraic (n : ℕ) (C : ℕ → ℝ[X]) (hC : C n ≠ 0) (M : ℝ) :
    ∃ x > max M 0, ∑ i ∈ Finset.range (n + 1), (C i).eval (Real.log x) * x ^ i ≠ 0 := by
  obtain ⟨t, ht, hne⟩ := exp_poly_ne_zero n C hC (max M 0)
  refine ⟨Real.exp t, ?_, by simpa [Real.log_exp] using hne⟩
  have := Real.add_one_le_exp t
  linarith

/-- No function `A` equal to the law's density `x^2 - 2x + 2 ln(1+x)`, up to a constant `e` and a term `c x`, obeys a polynomial equation
with `x`. The equation is written in the variables `(A - x^2 + 2x - c x - e)/2` and `1 + x`; that change of variables is polynomial both
ways, so every polynomial relation between `A` and `x` has this form. -/
theorem law_not_algebraic (A : ℝ → ℝ) (c e : ℝ)
    (hA : ∀ x > 0, A x = x ^ 2 - 2 * x + 2 * Real.log (1 + x) + c * x + e)
    (n : ℕ) (C : ℕ → ℝ[X]) (hC : C n ≠ 0) :
    ∃ x > 0, ∑ i ∈ Finset.range (n + 1),
      (C i).eval ((A x - (x ^ 2 - 2 * x) - c * x - e) / 2) * (1 + x) ^ i ≠ 0 := by
  obtain ⟨u, hu, hne⟩ := log_not_algebraic n C hC 1
  have hu1 : 1 < u := lt_of_le_of_lt (le_max_left _ _) hu
  refine ⟨u - 1, by linarith, ?_⟩
  have h1 : (A (u - 1) - ((u - 1) ^ 2 - 2 * (u - 1)) - c * (u - 1) - e) / 2 = Real.log u := by
    rw [hA (u - 1) (by linarith), show 1 + (u - 1) = u by ring]; ring
  rw [h1, show 1 + (u - 1) = u by ring]
  exact hne

/-- The largest power rules at high field. -/
theorem top_power (s : Finset ℝ) (c : ℝ → ℝ) (M : ℝ) (hM : M ∈ s) (hmax : ∀ p ∈ s, p ≤ M) :
    Tendsto (fun x : ℝ => ∑ p ∈ s, c p * x ^ (p - M)) atTop (𝓝 (c M)) := by
  have h : ∀ p ∈ s, Tendsto (fun x : ℝ => c p * x ^ (p - M)) atTop (𝓝 (if p = M then c p else 0)) := by
    intro p hp
    by_cases hpm : p = M
    · subst hpm; simp
    · have hlt : 0 < M - p := sub_pos.mpr (lt_of_le_of_ne (hmax p hp) hpm)
      have := (tendsto_rpow_neg_atTop hlt).const_mul (c p)
      simpa [hpm] using this
  have := tendsto_finsetSum s h
  simpa [Finset.sum_ite_eq', hM] using this

/-- **Order theorem.** A finite sum of real powers, all of order 3 or more (which the deep limit needs), with a nonzero coefficient on
its largest power, is not of order 2 at high field: divided by `x^2` it does not tend to a finite number. -/
theorem power_order (s : Finset ℝ) (c : ℝ → ℝ) (M : ℝ) (hM : M ∈ s) (hmax : ∀ p ∈ s, p ≤ M)
    (hlow : ∀ p ∈ s, 3 ≤ p) (hc : c M ≠ 0) (l : ℝ) :
    ¬ Tendsto (fun x : ℝ => (∑ p ∈ s, c p * x ^ p) / x ^ (2 : ℝ)) atTop (𝓝 l) := by
  intro h
  have hM2 : 0 < M - 2 := by linarith [hlow M hM]
  have h1 := h.mul (tendsto_rpow_neg_atTop hM2)
  rw [mul_zero] at h1
  have h2 := top_power s c M hM hmax
  have h3 : Tendsto (fun x : ℝ => ∑ p ∈ s, c p * x ^ (p - M)) atTop (𝓝 0) := by
    refine h1.congr' ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with x hx
    rw [Finset.sum_div, Finset.sum_mul]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [mul_div_assoc, ← Real.rpow_sub hx, mul_assoc, ← Real.rpow_add hx]
    congr 2; ring
  exact hc (tendsto_nhds_unique h2 h3)

/-- The cube is unchanged when lengths on the slice are stretched by `w` (volume `w^3`, `|a|` by `1/w`). -/
theorem cube_invariant (w V a : ℝ) (hw : w ≠ 0) : (w ^ 3 * V) * (a / w) ^ 3 = V * a ^ 3 := by
  field_simp

/-- Among whole powers of `|a|` only the cube is unchanged. -/
theorem only_the_cube (n : ℕ) (h : ∀ w > (0 : ℝ), w ^ 3 * (1 / w) ^ n = 1) : n = 3 := by
  have h2 := h 2 (by norm_num)
  rw [one_div, inv_pow, ← div_eq_mul_inv, div_eq_one_iff_eq (by positivity)] at h2
  exact (Nat.pow_right_injective (le_refl 2) (by exact_mod_cast h2)).symm

end NWT25

#print axioms NWT25.exp_poly_ne_zero
#print axioms NWT25.log_not_algebraic
#print axioms NWT25.law_not_algebraic
#print axioms NWT25.top_power
#print axioms NWT25.power_order
#print axioms NWT25.cube_invariant
#print axioms NWT25.only_the_cube
