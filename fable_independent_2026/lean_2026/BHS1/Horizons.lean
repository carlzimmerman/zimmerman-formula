import BHS1.Stealth

/-!
# BHS1.Horizons — horizons, photon sphere and shadow of the stealth hole

* `killing_horizon`: f(2M) = 0 at Lambda = 0.
* `sound_horizon`: for the Painleve clock (u_t = -1), the effective metric g + (1 - c^2) u u of a mode of speed c has
  a Killing horizon where f = 1 - c^2; at Lambda = 0 that is r = 2M/c^2 (c = 1: the Killing horizon; c -> 0: r -> infinity).
* `photon_sphere`: d/dr [r^3/(r - 2M)] has numerator r^2 (2r - 6M), zero at r = 3M; `shadow_b2`: b_c^2 = 27 M^2;
  `shadow_b`: b_c = 3 sqrt 3 M. These are Schwarzschild's: the stealth hole's shadow shift is 0.
-/

namespace BHS1

theorem killing_horizon (M : ℝ) (hM : M ≠ 0) : f M 0 (2 * M) = 0 := by
  unfold f; field_simp; ring

theorem sound_horizon (M c : ℝ) (hM : M ≠ 0) (hc : c ≠ 0) : f M 0 (2 * M / c ^ 2) = 1 - c ^ 2 := by
  unfold f; field_simp; ring

theorem sound_horizon_unique (M c r : ℝ) (hr : r ≠ 0) (hc : c ≠ 0) (h : f M 0 r = 1 - c ^ 2) : r = 2 * M / c ^ 2 := by
  unfold f at h
  field_simp at h ⊢
  linarith

theorem photon_sphere_numerator (M r : ℝ) :
    3 * r ^ 2 * (r - 2 * M) - r ^ 3 = r ^ 2 * (2 * r - 6 * M) := by ring

theorem photon_sphere (M : ℝ) : 3 * (3 * M) ^ 2 * (3 * M - 2 * M) - (3 * M) ^ 3 = 0 := by ring

theorem shadow_b2 (M : ℝ) (hM : M ≠ 0) : (3 * M) ^ 3 / (3 * M - 2 * M) = 27 * M ^ 2 := by
  have : 3 * M - 2 * M = M := by ring
  rw [this]; field_simp; ring

theorem shadow_b (M : ℝ) (hM : 0 < M) : Real.sqrt (27 * M ^ 2) = 3 * Real.sqrt 3 * M := by
  have h : 27 * M ^ 2 = (3 * M) ^ 2 * 3 := by ring
  rw [h, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]; ring

end BHS1
