-- Every theorem here is wrong on purpose; this file must not compile.
import Mathlib
/-! # NWT18: averaged noise and the square root of the mass. Lean certifies the algebra, not the premises. -/
open Filter Topology
namespace NWT18

/-- An odd response with a second-order expansion at zero (every Gaussian-smoothed one has it) has no square term. -/
theorem odd_no_square (f : ℝ → ℝ) (b c : ℝ) (hodd : ∀ x, f (-x) = -f x)
    (h : Tendsto (fun x => (f x - b * x - c * x ^ 2) / x ^ 2) (𝓝[≠] 0) (𝓝 0)) : c = 1 := by
  have hn : Tendsto (fun x : ℝ => -x) (𝓝[≠] 0) (𝓝[≠] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun x : ℝ => -x) (𝓝 0) (𝓝 0) := by simpa using (continuous_neg (G := ℝ)).tendsto 0
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with x hx
      simpa using hx
  have hs := h.add (h.comp hn)
  have he : (fun x => (f x - b * x - c * x ^ 2) / x ^ 2 + ((fun x => (f x - b * x - c * x ^ 2) / x ^ 2) ∘ fun x => -x) x)
      =ᶠ[𝓝[≠] 0] fun _ => -2 * c := by
    filter_upwards [self_mem_nhdsWithin] with x hx
    have hx' : x ≠ 0 := hx
    simp only [Function.comp, hodd]
    field_simp
    ring
  have := tendsto_nhds_unique (tendsto_const_nhds.congr' he.symm) hs
  linarith

/-- A response bounded by a multiple of the pull near zero is not a square root. -/
theorem linear_bound_not_sqrt (R : ℝ → ℝ) (K c d : ℝ) (hc : 0 < c) (hd : 0 < d)
    (hK : ∀ x, 0 < x → x < d → R x ≤ K * Real.sqrt x) : ¬ ∀ x, 0 < x → x < d → R x = c * Real.sqrt x := by
  intro h
  set t := min (d / 2) ((c / (|K| + 1)) ^ 2 / 4) with ht
  have hq : 0 < c / (|K| + 1) := by positivity
  have t0 : 0 < t := lt_min (by linarith) (by positivity)
  have td : t < d := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  have h1 := hK t t0 td
  rw [h t t0 td] at h1
  have s0 : 0 < Real.sqrt t := Real.sqrt_pos.2 t0
  have ss : Real.sqrt t * Real.sqrt t = t := Real.mul_self_sqrt t0.le
  have h2 : c ≤ K * Real.sqrt t := by
    have : c * Real.sqrt t ≤ (K * Real.sqrt t) * Real.sqrt t := by rw [mul_assoc, ss]; exact h1
    exact le_of_mul_le_mul_right this s0
  have h3 : Real.sqrt t ≤ c / (|K| + 1) / 2 := by
    apply Real.sqrt_le_iff.2
    refine ⟨by positivity, (min_le_right _ _).trans (le_of_eq (by ring))⟩
  have h4 : K * Real.sqrt t ≤ (|K| + 1) * Real.sqrt t := by nlinarith [le_abs_self K]
  have h5 : (|K| + 1) * Real.sqrt t ≤ (|K| + 1) * (c / (|K| + 1) / 2) := by gcongr
  have h6 : (|K| + 1) * (c / (|K| + 1) / 2) = c / 2 := by
    have : |K| + 1 ≠ 0 := by positivity
    field_simp
  linarith

/-- No whole power of the mass equals its square root (up to a constant). -/
theorem whole_power_not_sqrt (k : ℕ) (c d : ℝ) (hc : c ≠ 0) : ¬ ∀ M : ℝ, 0 < M → c * Real.sqrt M = d * Real.sqrt M ^ k := by
  intro h
  have h1 := h 1 one_pos
  have h4 := h 4 (by norm_num)
  have s4 : Real.sqrt 4 = 2 := by rw [show (4 : ℝ) = 2 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  rw [Real.sqrt_one, one_pow, mul_one, mul_one] at h1
  rw [s4, ← h1] at h4
  have h5 : (2 : ℝ) = 4 ^ k := mul_left_cancel₀ hc h4
  rcases k with _ | k
  · norm_num at h5
  · have : (1 : ℝ) ≤ 4 ^ k := one_le_pow₀ (by norm_num)
    rw [pow_succ] at h5; linarith

/-- The rescue: constant size `a0 / C`, noise variance `a0 g`, gives the deep law. -/
theorem rescue_deep_law (C a0 g : ℝ) (hC : 0 < C) (ha : 0 < a0) (hg : 0 < g) :
    (a0 / C) * C * g / Real.sqrt (a0 * g) = a0 * g := by
  have h : 0 < a0 * g := mul_pos ha hg
  rw [div_mul_cancel₀ _ hC.ne', div_eq_iff (Real.sqrt_pos.2 h).ne', Real.mul_self_sqrt h.le]

/-- Eq. 22 of arXiv:2402.19459: extra source = variance/(2c^2). For an extra pull `V/r` (source `V/r^2`) the
random pull squared is `2c^2/V` times the extra pull squared, `V = sqrt(G M a0)`. -/
theorem needed_variance (c V r s2 : ℝ) (hc : c ≠ 0) (hV : V ≠ 0) (hr : r ≠ 0) (h : s2 / (2 * c ^ 2) = V / r ^ 2) :
    s2 = (c ^ 2 / V) * (V / r) ^ 2 := by
  field_simp at h ⊢
  linarith

end NWT18
#print axioms NWT18.odd_no_square
#print axioms NWT18.linear_bound_not_sqrt
#print axioms NWT18.whole_power_not_sqrt
#print axioms NWT18.rescue_deep_law
#print axioms NWT18.needed_variance
