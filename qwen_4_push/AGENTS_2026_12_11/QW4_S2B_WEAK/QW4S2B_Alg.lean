import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
# QW4S2B_Alg — pure real algebra for the S2b weak-existence estimates

Part of lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only: adopts
nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
No footing numbers appear here: this lane is pure mathematics on the static AQUAL sector.

Growth-function comparisons used by the renormalised-energy estimates of
`closure_2026_12_11/SPINE4_lean_foundations/S2b/WEAK_EXISTENCE.md`, and the matched radial
profile bijection of that proof (frozen criteria T2 and T8).
-/

open Set Filter Topology

namespace QW4.S2bWeak

/-- The mixed-growth density of WEAK_EXISTENCE.md: `s^3/(a+s)` for `s ≥ 0`, `a > 0`. -/
noncomputable def growthDen (a s : ℝ) : ℝ := s ^ 3 / (a + s)

/-- T2: replacing the scalar argument by `s/2` reduces the growth function by a factor at
most eight. -/
theorem growth_half_eighth {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) :
    growthDen a (t / 2) ≥ (1 / 8) * growthDen a t := by
  have h1 : 0 < a + t / 2 := by linarith
  have h2 : 0 < a + t := by linarith
  have hdiff : growthDen a (t / 2) - (1 / 8) * growthDen a t =
      t ^ 4 / (16 * ((a + t / 2) * (a + t))) := by
    simp only [growthDen]
    field_simp
    ring
  have hnn : 0 ≤ t ^ 4 / (16 * ((a + t / 2) * (a + t))) := by positivity
  linarith

/-- The quarter companion of T2 used by the integrated midpoint gap:
`(t/4)^3/(a + t/4) ≥ t^3/(64 (a+t))` for `t ≥ 0`, `a > 0`. -/
theorem growth_quarter_sixtyfourth {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) :
    growthDen a (t / 4) ≥ (1 / 64) * growthDen a t := by
  have ht2 : 0 ≤ t / 2 := by linarith
  have h1 := growth_half_eighth (a := a) (t := t / 2) ha ht2
  have h2 := growth_half_eighth (a := a) (t := t) ha ht
  have e : growthDen a (t / 4) = growthDen a (t / 2 / 2) := by ring_nf
  rw [e]
  calc growthDen a (t / 2 / 2) ≥ (1 / 8) * growthDen a (t / 2) := h1
    _ ≥ (1 / 8) * ((1 / 8) * growthDen a t) := by
        exact mul_le_mul_of_nonneg_left h2 (by norm_num)
    _ = (1 / 64) * growthDen a t := by ring

/-! ## The matched radial profile -/

/-- The radial flux profile `d(t) = (2c/a^2) t^2/(a+t)`. -/
noncomputable def radFlux (c a : ℝ) (t : ℝ) : ℝ := (2 * c / a ^ 2) * t ^ 2 / (a + t)

/-- Its explicit inverse on `[0, ∞)`: the positive root of `2c t^2 - a^3 s = a^2 s t`. -/
noncomputable def radFluxInv (c a : ℝ) (s : ℝ) : ℝ :=
  a ^ 2 * (s + Real.sqrt (s ^ 2 + 8 * c * s / a)) / (4 * c)

/-- T8 part 1: the profile vanishes at the origin. -/
theorem radFlux_zero (c a : ℝ) : radFlux c a 0 = 0 := by simp [radFlux]

/-- T8 part 2: the profile is strictly increasing on `[0, ∞)`. -/
theorem radFlux_strictMonoOn {c a : ℝ} (hc : 0 < c) (ha : 0 < a) :
    StrictMonoOn (radFlux c a) (Ici 0) := by
  intro s hs t ht hst
  have hs0 : 0 ≤ s := hs
  have ht0 : 0 ≤ t := ht
  have hden1 : 0 < a + s := by linarith
  have hden2 : 0 < a + t := by linarith
  have hkey : radFlux c a t - radFlux c a s =
      (2 * c / a ^ 2) * ((t - s) * (a * (t + s) + s * t) / ((a + t) * (a + s))) := by
    simp only [radFlux]
    field_simp
    ring
  have hpos : 0 < (2 * c / a ^ 2) * ((t - s) * (a * (t + s) + s * t) / ((a + t) * (a + s))) := by
    refine mul_pos (by positivity) (div_pos ?_ (by positivity))
    exact mul_pos (by linarith) (by nlinarith)
  linarith

/-- T8 part 3: the profile maps `[0, ∞)` into `[0, ∞)`. -/
theorem radFlux_mapsTo {c a : ℝ} (hc : 0 < c) (ha : 0 < a) :
    MapsTo (radFlux c a) (Ici 0) (Ici 0) := by
  intro t ht
  have ht0 : 0 ≤ t := ht
  simp only [radFlux, mem_Ici]
  exact div_nonneg (mul_nonneg (by positivity) (sq_nonneg t)) (by linarith : 0 ≤ a + t)

/-- T8 part 4a: the explicit inverse is a left inverse of the profile on `[0, ∞)`. -/
theorem radFluxInv_left_inv {c a : ℝ} (hc : 0 < c) (ha : 0 < a) {t : ℝ} (ht : 0 ≤ t) :
    radFluxInv c a (radFlux c a t) = t := by
  have hden : 0 < a + t := by linarith
  set Y : ℝ := radFlux c a t with hY
  have hYeq : Y = (2 * c / a ^ 2) * t ^ 2 / (a + t) := rfl
  have harg : 0 ≤ Y ^ 2 + 8 * c * Y / a := by
    rw [hYeq]; positivity
  have htarget : 0 ≤ 4 * c * t / a ^ 2 - Y := by
    rw [hYeq]
    have e : 4 * c * t / a ^ 2 - (2 * c / a ^ 2) * t ^ 2 / (a + t) =
        (2 * c / a ^ 2) * (t * (2 * a + t) / (a + t)) := by
      field_simp
      ring
    rw [e]
    positivity
  have hsq : (4 * c * t / a ^ 2 - Y) ^ 2 = Y ^ 2 + 8 * c * Y / a := by
    rw [hYeq]
    field_simp
    ring
  have hsqrt : Real.sqrt (Y ^ 2 + 8 * c * Y / a) = 4 * c * t / a ^ 2 - Y := by
    rw [Real.sqrt_eq_iff_mul_self_eq harg htarget]
    simpa [sq] using hsq.symm
  simp only [radFluxInv, hY] at *
  rw [hsqrt]
  field_simp
  ring

/-- T8 part 4b: the profile is a right inverse of the explicit inverse on `[0, ∞)`. -/
theorem radFlux_right_inv {c a : ℝ} (hc : 0 < c) (ha : 0 < a) {s : ℝ} (hs : 0 ≤ s) :
    radFlux c a (radFluxInv c a s) = s := by
  have harg : 0 ≤ s ^ 2 + 8 * c * s / a := by positivity
  set R : ℝ := Real.sqrt (s ^ 2 + 8 * c * s / a) with hRdef
  have hR : 0 ≤ R := Real.sqrt_nonneg _
  have hR2 : R ^ 2 = s ^ 2 + 8 * c * s / a := Real.sq_sqrt harg
  have hR2' : R ^ 2 * a = s ^ 2 * a + 8 * c * s := by
    field_simp at hR2 ⊢
    linarith
  have hpos : 0 < 4 * c + a * s + a * R := by
    have h1 : 0 ≤ a * s := by positivity
    have h2 : 0 ≤ a * R := by positivity
    linarith
  have heq : radFlux c a (radFluxInv c a s) =
      a * (s + R) ^ 2 / (2 * (4 * c + a * s + a * R)) := by
    simp only [radFlux, radFluxInv, hRdef]
    field_simp
    ring
  rw [heq]
  have hgoal : a * (s + R) ^ 2 = 2 * s * (4 * c + a * s + a * R) := by
    nlinarith [hR2']
  rw [hgoal]
  field_simp

/-- T8 part 5: the explicit inverse is strictly increasing on `[0, ∞)`. -/
theorem radFluxInv_strictMonoOn {c a : ℝ} (hc : 0 < c) (ha : 0 < a) :
    StrictMonoOn (radFluxInv c a) (Ici 0) := by
  intro s1 hs1 s2 hs2 hlt
  have hs1' : 0 ≤ s1 := hs1
  have hs2' : 0 ≤ s2 := hs2
  have h1 : 0 ≤ radFluxInv c a s1 := by
    simp only [radFluxInv]
    exact div_nonneg (mul_nonneg (sq_nonneg a) (add_nonneg hs1' (Real.sqrt_nonneg _))) (by positivity)
  have h2 : 0 ≤ radFluxInv c a s2 := by
    simp only [radFluxInv]
    exact div_nonneg (mul_nonneg (sq_nonneg a) (add_nonneg hs2' (Real.sqrt_nonneg _))) (by positivity)
  have e1 : radFlux c a (radFluxInv c a s1) = s1 := radFlux_right_inv hc ha hs1
  have e2 : radFlux c a (radFluxInv c a s2) = s2 := radFlux_right_inv hc ha hs2
  by_contra hnot
  push Not at hnot
  have hmono : MonotoneOn (radFlux c a) (Ici 0) := (radFlux_strictMonoOn hc ha).monotoneOn
  have hle := hmono h2 h1 hnot
  rw [e2, e1] at hle
  exact (not_le_of_gt hlt) hle

/-- T8 part 6: the profile maps `[0, ∞)` ONTO `[0, ∞)` (surjectivity via the explicit
inverse). -/
theorem radFlux_surjOn {c a : ℝ} (hc : 0 < c) (ha : 0 < a) :
    SurjOn (radFlux c a) (Ici 0) (Ici 0) := by
  intro s hs
  refine ⟨radFluxInv c a s, ?_, radFlux_right_inv hc ha hs⟩
  have hs0 : 0 ≤ s := hs
  simp only [radFluxInv, mem_Ici]
  exact div_nonneg (mul_nonneg (sq_nonneg a) (add_nonneg hs0 (Real.sqrt_nonneg _))) (by positivity)

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
