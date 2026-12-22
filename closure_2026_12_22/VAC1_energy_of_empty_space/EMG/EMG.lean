import Mathlib
/-! # EMG: the algebra behind an a0 made by halos (kappa is NOT derived here)
1. `equal_point`: in form B, g^2 = b (g + a0), the extra pull g - b equals b exactly at b = a0/2. Used for reading E.
2. `extra_lt_ceiling`: the extra pull of form B always stays under a0. Used for reading C.
3. `kappa_is_speed`: a halo with mean density rho inside its inner radius R has the pull V sqrt(4 pi G rho/3); set equal to
   k c sqrt(G rho_v) this gives k = sqrt(4 pi/3) sqrt(rho/rho_v) V/c. The vacuum enters only as a divisor.
4. `flat_iff`: with density ~ s^3, s ~ M^(-(n+3)/6), the pull ~ density^(2/3) M^(1/3) has mass exponent -(n+2)/3: one pull for all masses iff n = -2.
5. `no_pure_number`: same vacuum and density contrast, two halo speeds: two different kappa. A freeze-out that fixes the density alone cannot fix kappa.
Premises: Newton's gravity, the halo's density, the ripples' power law. -/
open Real
namespace EMG

theorem equal_point {g b a : ℝ} (hb : 0 < b) (h : g ^ 2 = b * (g + a)) : g - b = b ↔ (b = a / 2 ∧ g = 2 * b) := by
  constructor
  · intro e
    have hg : g = 2 * b := by linarith
    subst hg
    have : b * (2 * b - a) = 0 := by nlinarith
    rcases mul_eq_zero.mp this with h0 | h0
    · exact absurd h0 hb.ne'
    · exact ⟨by linarith, rfl⟩
  · rintro ⟨_, h2⟩; linarith

theorem extra_lt_ceiling {g b a : ℝ} (hb : 0 < b) (ha : 0 < a) (hg : 0 < g) (h : g ^ 2 = b * (g + a)) : 0 < g - b ∧ g - b < a := by
  have h1 : g * (g - b) = b * a := by nlinarith
  have h2 : 0 < g - b := by
    by_contra hc
    push Not at hc
    nlinarith [mul_pos hb ha, mul_nonneg hg.le (sub_nonneg.mpr (sub_nonpos.mp hc))]
  refine ⟨h2, ?_⟩
  have h3 : b < g := by linarith
  by_contra hc
  push Not at hc
  nlinarith [mul_pos ha (sub_pos.mpr h3), mul_le_mul_of_nonneg_left hc hg.le]

/-- V^2 = G M/R with M = (4 pi/3) rho R^3; the pull is V^2/R. -/
theorem kappa_is_speed {G rho rv V R c k : ℝ} (hG : 0 < G) (hr : 0 < rho) (hv : 0 < rv) (hV : 0 < V) (hR : 0 < R) (hc : 0 < c)
    (hM : V ^ 2 = G * (4 * π / 3 * rho * R ^ 3) / R) (hk : V ^ 2 / R = k * c * sqrt (G * rv)) :
    k = sqrt (4 * π / 3) * sqrt (rho / rv) * (V / c) := by
  have hq : V ^ 2 = (4 * π / 3) * (G * rho) * R ^ 2 := by rw [hM]; field_simp
  have hVR : V / R = sqrt (4 * π / 3) * sqrt (G * rho) := by
    rw [← sqrt_mul (by positivity)]
    symm; rw [sqrt_eq_iff_mul_self_eq (by positivity) (by positivity)]
    field_simp; nlinarith
  have hs : sqrt (G * rho) = sqrt (rho / rv) * sqrt (G * rv) := by
    rw [← sqrt_mul (by positivity)]; congr 1; field_simp
  have hp : 0 < sqrt (G * rv) := sqrt_pos.mpr (by positivity)
  have e : k * c * sqrt (G * rv) = V * (sqrt (4 * π / 3) * (sqrt (rho / rv) * sqrt (G * rv))) := by
    rw [← hk, ← hs, ← hVR]; ring
  have e2 : k * c = V * (sqrt (4 * π / 3) * sqrt (rho / rv)) := by
    apply mul_right_cancel₀ hp.ne'; rw [e]; ring
  field_simp; linarith

theorem pull_exponent {M n : ℝ} (hM : 0 < M) :
    (((M ^ (-(n + 3) / 6)) ^ (3:ℝ)) ^ ((2:ℝ) / 3)) * M ^ ((1:ℝ) / 3) = M ^ (-(n + 2) / 3) := by
  rw [← rpow_mul hM.le, ← rpow_mul hM.le, ← rpow_add hM]; congr 1; ring

theorem flat_iff (n : ℝ) : (∀ M : ℝ, 0 < M → M ^ (-(n + 2) / 3) = 1) ↔ n = -2 := by
  constructor
  · intro h
    have h2 := h 2 (by norm_num)
    have h3 := congrArg log h2
    rw [log_rpow (by norm_num), log_one] at h3
    rcases mul_eq_zero.mp h3 with h4 | h4
    · linarith
    · exact absurd h4 (log_pos (by norm_num)).ne'
  · rintro rfl M _; norm_num

theorem no_pure_number {x c V1 V2 : ℝ} (hx : 0 < x) (hc : 0 < c) (h : V1 ≠ V2) :
    sqrt (4 * π / 3) * sqrt x * (V1 / c) ≠ sqrt (4 * π / 3) * sqrt x * (V2 / c) := by
  have hp : sqrt (4 * π / 3) * sqrt x ≠ 0 := (mul_pos (sqrt_pos.mpr (by positivity)) (sqrt_pos.mpr hx)).ne'
  intro e
  exact h ((div_left_inj' hc.ne').mp (mul_left_cancel₀ hp e))

end EMG
#print axioms EMG.equal_point
#print axioms EMG.extra_lt_ceiling
#print axioms EMG.kappa_is_speed
#print axioms EMG.pull_exponent
#print axioms EMG.flat_iff
#print axioms EMG.no_pure_number
