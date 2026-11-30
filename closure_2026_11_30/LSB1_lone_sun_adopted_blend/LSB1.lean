/-
LSB1 algebra certificate. Lane: the lone Sun under the adopted Pi^6 blend (b = rho_DE).
Folder closure_2026_11_30/LSB1_lone_sun_adopted_blend. Written 2026-11-30 with the lane.
It certifies only algebraic steps the lane uses; not the physics, no number of the lane, and no label.
  wm_identity: p/(1-p) - p = p^2/(1-p) (the cancellation-free form of Wp - Y).
  dW_identity: 1/(1-p)^2 - 1 = p(2-p)/(1-p)^2 (the cancellation-free V'').
  Vpp_nonneg, Vpp_pos: V'' = 1/(1-p)^2 - 1 is >= 0 on [0,1) and > 0 on (0,1) (convex potential; strict off Y = 0).
  Wp_odd: the action's Wp(Y) = Y/(1-|Y|) is odd.
  nonodd_differs: the code form Y/(1-Y) differs from it at every Y < 0 (with Y > -1).
  law_root: Y = (-g + sqrt(g^2+4g))/2 solves Y^2 + gY - g = 0 (so Wp(Y) - Y = g, the law, for 0 <= Y < 1).
  quad_branch: b^2 ((Z/b)^2/2) = Z^2/2 (the blend is the raw quadratic for Pi >= b).
  power_branch_Fpp: for f = A q^6, the second derivative b^2 f''(Z/b)/b^2 = 30 A (Z/b)^4 (soft below b).
  hedgehog_Z: Z = s^-2 d(s^2 y)/ds = 2 y / s for constant Y = y (written 2 s y / s^2).
  s3_identity: a0 Y r / (G M / r) = (r/L)^2 Y / ystar with ystar = G M / (L^2 a0).
  lambda_sq: lambda^2 = F''/(2 V'') is 0 when F'' = 0 (no screening where the stiffness is off).
kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem wm_identity (p : ℝ) (hp : p < 1) : p / (1 - p) - p = p ^ 2 / (1 - p) := by
  have h : (1 - p) ≠ 0 := by linarith
  field_simp
  ring

theorem dW_identity (p : ℝ) (hp : p < 1) : 1 / (1 - p) ^ 2 - 1 = p * (2 - p) / (1 - p) ^ 2 := by
  have h : (1 - p) ≠ 0 := by linarith
  field_simp
  ring

theorem Vpp_nonneg (p : ℝ) (h0 : 0 ≤ p) (h1 : p < 1) : 0 ≤ p * (2 - p) / (1 - p) ^ 2 := by
  have : 0 ≤ 2 - p := by linarith
  positivity

theorem Vpp_pos (p : ℝ) (h0 : 0 < p) (h1 : p < 1) : 0 < p * (2 - p) / (1 - p) ^ 2 := by
  have : 0 < 2 - p := by linarith
  have : 0 < 1 - p := by linarith
  positivity

theorem Wp_odd (y : ℝ) : (-y) / (1 - |(-y)|) = -(y / (1 - |y|)) := by
  rw [abs_neg]; ring

theorem nonodd_differs (y : ℝ) (h0 : y < 0) (h1 : -1 < y) : y / (1 - y) ≠ y / (1 - |y|) := by
  rw [abs_of_neg h0]
  intro h
  have ha : (1 - y) ≠ 0 := by linarith
  have hb : (1 - -y) ≠ 0 := by linarith
  field_simp at h
  nlinarith

theorem law_root (g : ℝ) (hg : 0 ≤ g) :
    ((-g + Real.sqrt (g ^ 2 + 4 * g)) / 2) ^ 2 + g * ((-g + Real.sqrt (g ^ 2 + 4 * g)) / 2) - g = 0 := by
  have h : Real.sqrt (g ^ 2 + 4 * g) ^ 2 = g ^ 2 + 4 * g := Real.sq_sqrt (by positivity)
  nlinarith [h]

theorem quad_branch (b Z : ℝ) (hb : b ≠ 0) : b ^ 2 * ((Z / b) ^ 2 / 2) = Z ^ 2 / 2 := by
  field_simp

theorem power_branch_Fpp (A b Z : ℝ) (hb : b ≠ 0) :
    b ^ 2 * (30 * A * (Z / b) ^ 4) / b ^ 2 = 30 * A * (Z / b) ^ 4 := by
  field_simp

theorem hedgehog_Z (s y : ℝ) (hs : s ≠ 0) : (2 * s * y) / s ^ 2 = 2 * y / s := by
  field_simp

theorem s3_identity (a0 Y r G M L : ℝ) (ha : a0 ≠ 0) (hr : r ≠ 0) (hG : G ≠ 0) (hM : M ≠ 0) (hL : L ≠ 0) :
    a0 * Y * r / (G * M / r) = (r / L) ^ 2 * Y / (G * M / (L ^ 2 * a0)) := by
  field_simp

theorem lambda_sq (Vpp : ℝ) : (0 : ℝ) / (2 * Vpp) = 0 := by simp
