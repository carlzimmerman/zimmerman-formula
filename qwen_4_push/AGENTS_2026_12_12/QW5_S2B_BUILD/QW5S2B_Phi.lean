import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Calculus.MeanValue

/-!
# QW5_S2B_BUILD — the exact AQUAL density `|g|^3 / (a0 + |g|)`

The record's energy density (see `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean`,
`formB_flux_lower`, `formB_bregman_lower`, `formB_midpoint_gap`; and `S2b/WEAK_EXISTENCE.md`)
is `phi(s) = s^3 / (a0 + s)`, with no outer exponent and no quadratic replacement. This module
freezes the scalar facts about `phi` that the space and the direct method consume.
-/

open Set

namespace QW5.S2bBuild

noncomputable section

/-- The record's exact energy density, `phi a s = s^3/(a+s)`. -/
def phi (a s : ℝ) : ℝ := s ^ 3 / (a + s)

variable {a s t : ℝ}

theorem phi_nonneg (ha : 0 < a) (hs : 0 ≤ s) : 0 ≤ phi a s := by
  unfold phi
  positivity

theorem phi_pos (ha : 0 < a) (hs : 0 < s) : 0 < phi a s := by
  unfold phi
  positivity

theorem phi_eq_zero_iff (ha : 0 < a) (hs : 0 ≤ s) : phi a s = 0 ↔ s = 0 := by
  unfold phi
  constructor
  · intro h
    have hden : a + s ≠ 0 := by positivity
    have hnum : s ^ 3 = 0 := by
      by_contra hc
      exact absurd h (div_ne_zero hc hden)
    exact pow_eq_zero_iff (n := 3) (by norm_num) |>.1 hnum
  · intro h
    subst h
    simp

/-- `phi s <= s^2`: the exact density is dominated by the quadratic, at every scale. -/
theorem phi_le_sq (ha : 0 < a) (hs : 0 ≤ s) : phi a s ≤ s ^ 2 := by
  unfold phi
  rw [div_le_iff₀ (by positivity)]
  nlinarith [sq_nonneg s, mul_nonneg ha.le hs, mul_nonneg ha.le (sq_nonneg s)]

/-- `s^2/2 - a^2/2 <= phi s`: the exact density is quadratically coercive up to the fixed
offset `a^2/2`. The offset is exactly what the direct method must carry. -/
theorem phi_ge_quad (ha : 0 < a) (hs : 0 ≤ s) : s ^ 2 / 2 - a ^ 2 / 2 ≤ phi a s := by
  unfold phi
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (s - a), mul_nonneg ha.le hs, mul_nonneg (sq_nonneg s) hs,
    mul_nonneg (mul_nonneg ha.le ha.le) hs, mul_nonneg (mul_nonneg ha.le hs) hs,
    mul_nonneg (mul_nonneg (sq_nonneg s) ha.le) hs, sq_nonneg a]

/-- Small-gradient regime: below `a`, `phi` is bounded below by the cubic `s^3/(2a)`. -/
theorem phi_ge_cubic_small (ha : 0 < a) (hs : 0 ≤ s) (hsa : s ≤ a) : s ^ 3 / (2 * a) ≤ phi a s := by
  unfold phi
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg hs (sq_nonneg s), mul_nonneg ha.le (sq_nonneg s)]

/-- Large-gradient regime: above `a`, `phi` is bounded below by the quadratic `s^2/2`. -/
theorem phi_ge_quad_large (ha : 0 < a) (has : a ≤ s) : s ^ 2 / 2 ≤ phi a s := by
  unfold phi
  have hden : (0:ℝ) < a + s := by linarith
  rw [le_div_iff₀ hden]
  nlinarith [mul_le_mul_of_nonneg_right has (sq_nonneg s), mul_nonneg ha.le (sq_nonneg s)]

/-- Monotonicity of the exact density on `[0,infinity)`. -/
theorem phi_mono (ha : 0 < a) (hs : 0 ≤ s) (hst : s ≤ t) : phi a s ≤ phi a t := by
  unfold phi
  have ht : 0 ≤ t := hs.trans hst
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonpos_of_nonneg_of_nonpos ha.le (sub_nonpos.mpr (pow_le_pow_left₀ hs hst 3)),
    mul_nonneg (mul_nonneg hs ht) (sub_nonneg.mpr (pow_le_pow_left₀ hs hst 2))]

/-- `a^3 <= (a+s)(a+t)(a+(s+t)/2)` on `[0,infinity)`: the product in the midpoint identity is
at least `a^3`. -/
theorem phi_prod_ge (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) :
    a ^ 3 ≤ (a + s) * (a + t) * (a + (s + t) / 2) := by
  have h1 : a * a ≤ (a + s) * (a + t) := by
    have := mul_le_mul (le_add_of_nonneg_right hs) (le_add_of_nonneg_right ht) ha.le
      (by positivity : (0:ℝ) ≤ a + s)
    simpa using this
  calc a ^ 3 = (a * a) * a := by ring
    _ ≤ ((a + s) * (a + t)) * (a + (s + t) / 2) := by
      refine mul_le_mul h1 (by linarith) ha.le (by positivity)
    _ = (a + s) * (a + t) * (a + (s + t) / 2) := by ring

/-- Strict version of `phi_prod_ge` when `s != t`. -/
theorem phi_prod_gt (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) (hne : s ≠ t) :
    a ^ 3 < (a + s) * (a + t) * (a + (s + t) / 2) := by
  have hstrict : a * a < (a + s) * (a + t) := by
    rcases lt_or_gt_of_ne hne with h | h
    · have ht' : 0 < t := lt_of_le_of_lt hs h
      calc a * a ≤ (a + s) * a := mul_le_mul_of_nonneg_right (by linarith) ha.le
        _ < (a + s) * (a + t) := mul_lt_mul_of_pos_left (by linarith) (by positivity)
    · have hs' : 0 < s := lt_of_le_of_lt ht h
      calc a * a ≤ (a + t) * a := mul_le_mul_of_nonneg_right (by linarith) ha.le
        _ < (a + t) * (a + s) := mul_lt_mul_of_pos_left (by linarith) (by positivity)
        _ = (a + s) * (a + t) := by ring
  calc a ^ 3 = (a * a) * a := by ring
    _ < ((a + s) * (a + t)) * (a + (s + t) / 2) := by
      refine mul_lt_mul hstrict (by linarith) ha (by positivity)
    _ = (a + s) * (a + t) * (a + (s + t) / 2) := by ring

/-- **Exact midpoint identity.** For the record's density,
`(phi s + phi t)/2 - phi ((s+t)/2) = (s-t)^2/4 * (1 - a^3/((a+s)(a+t)(a+(s+t)/2)))`.
Everything below about strict convexity is a corollary of this identity; the right-hand
factor is positive on `[0,infinity)` whenever `s != t`. -/
theorem phi_midpoint_identity (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) :
    (phi a s + phi a t) / 2 - phi a ((s + t) / 2) =
      (s - t) ^ 2 / 4 * (1 - a ^ 3 / ((a + s) * (a + t) * (a + (s + t) / 2))) := by
  have hs' : 0 < a + s := by positivity
  have ht' : 0 < a + t := by positivity
  have hm' : 0 < a + (s + t) / 2 := by positivity
  unfold phi
  field_simp
  ring

/-- The midpoint gap of the exact density is non-negative. -/
theorem phi_midpoint_gap_nonneg (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) :
    phi a ((s + t) / 2) ≤ (phi a s + phi a t) / 2 := by
  have hid := phi_midpoint_identity ha hs ht
  have hden : 0 < (a + s) * (a + t) * (a + (s + t) / 2) := by positivity
  have hfac : 0 ≤ 1 - a ^ 3 / ((a + s) * (a + t) * (a + (s + t) / 2)) :=
    sub_nonneg.mpr ((div_le_one hden).mpr (phi_prod_ge ha hs ht))
  have := mul_nonneg (by positivity : (0:ℝ) ≤ (s - t) ^ 2 / 4) hfac
  linarith [hid]

/-- **Strict convexity of the exact density on `[0,infinity)`**, in midpoint form. -/
theorem phi_strict_midpoint (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) (hne : s ≠ t) :
    phi a ((s + t) / 2) < (phi a s + phi a t) / 2 := by
  have hid := phi_midpoint_identity ha hs ht
  have hsq : 0 < (s - t) ^ 2 / 4 := by
    have : s - t ≠ 0 := sub_ne_zero.mpr hne
    positivity
  have hden : 0 < (a + s) * (a + t) * (a + (s + t) / 2) := by positivity
  have hfac : 0 < 1 - a ^ 3 / ((a + s) * (a + t) * (a + (s + t) / 2)) :=
    sub_pos.mpr ((div_lt_one hden).mpr (phi_prod_gt ha hs ht hne))
  have := mul_pos hsq hfac
  linarith [hid]

/-- **The split inequality.** `min (s^2) (s^3/(4a)) <= 32 * phi (s/4)`. This is the exact
quantitative form consumed by the Holder split at scale `a` in the direct method: above
`s = 4a` the quadratic branch is controlled by `phi`, below it the cubic branch is. -/
theorem phi_split (ha : 0 < a) (hs : 0 ≤ s) :
    min (s ^ 2) (s ^ 3 / (4 * a)) ≤ 32 * phi a (s / 4) := by
  have h32 : 32 * phi a (s / 4) = 2 * s ^ 3 / (4 * a + s) := by
    unfold phi
    field_simp
    ring
  rw [h32]
  rcases le_or_gt s (4 * a) with h | h
  · rw [min_eq_right]
    · rw [div_le_div_iff₀ (by positivity) (by positivity)]
      have hh : s ^ 3 * s ≤ s ^ 3 * (4 * a) := mul_le_mul_of_nonneg_left h (by positivity : (0:ℝ) ≤ s ^ 3)
      nlinarith [hh]
    · rw [div_le_iff₀ (by positivity)]
      have hh : s ^ 3 * s ≤ s ^ 3 * (4 * a) := mul_le_mul_of_nonneg_left h (by positivity : (0:ℝ) ≤ s ^ 3)
      nlinarith [hh]
  · rw [min_eq_left]
    · rw [le_div_iff₀ (by positivity)]
      nlinarith [mul_nonneg ha.le (sq_nonneg s)]
    · rw [le_div_iff₀ (by positivity)]
      nlinarith [sq_nonneg s, mul_nonneg ha.le (sq_nonneg s)]

/-- Continuity of the exact density on `[0,infinity)`. -/
theorem phi_continuousOn (ha : 0 < a) : ContinuousOn (phi a) (Ici 0) := by
  unfold phi
  have hden : ∀ s ∈ Ici (0:ℝ), (a + s) ≠ 0 := by
    intro s hs h
    have hs' : 0 ≤ s := hs
    linarith
  exact (continuousOn_id.pow 3).div (continuousOn_const.add continuousOn_id) hden

end

end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
