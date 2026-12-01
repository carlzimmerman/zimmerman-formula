/-
L3K1 algebra certificate. Lane: Neon's round-4 L3-norm khronon, folder closure_2026_12_01/L3K1_l3_norm_khronon.
It certifies only algebraic steps the lane uses; not the physics, no number of the lane, and no label.
  w_root: w = (1 + sqrt(1 + 4 x^3))/2 solves w^2 - w - x^3 = 0 (x >= 0).
  w_ge_one: w >= 1 for x >= 0.
  mu_cube: on w^2 = w + x^3, mu^3 = x^3 / w^2 equals x^3 / (x^3 + w).
  mu_cube_lt_one, mu_cube_nonneg: 0 <= mu^3 < 1.
  one_minus_mu_cube: 1 - x^3/(x^3 + w) = w/(x^3 + w) (the high-x deficit, delta g/g_N).
  w_at_one: w(1) = (1 + sqrt 5)/2 = phi;  mu3_at_one: mu(1)^3 = 1/phi^2 (mu(1) = phi^(-2/3)).
  beta_lambda_sq: beta (2/sqrt beta)^2 = 4;  a2_cancel: 2 a^2 - (beta/2) lambda^2 a^2 = 0 at lambda = 2/sqrt beta.
  frw_gcosmo: 6 + 9 beta/2 = 6 (1 + 3 beta/4) (G_cosmo = G/(1 + 3 beta/4)).
  alphaT_identity: 2 - 2 x / w^(2/3) = 2 (1 - mu) written as 2 - 2 m = 2 (1 - m).
  monomial_norm: (3 lw/4) kappa = 1 and lw kappa^3 = beta give kappa^2 = 3 beta/4 (twin T1 normalisation).
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

noncomputable def wfun (x : ℝ) : ℝ := (1 + Real.sqrt (1 + 4 * x ^ 3)) / 2

theorem w_root (x : ℝ) (hx : 0 ≤ x) : wfun x ^ 2 - wfun x - x ^ 3 = 0 := by
  unfold wfun
  have h : Real.sqrt (1 + 4 * x ^ 3) ^ 2 = 1 + 4 * x ^ 3 := Real.sq_sqrt (by positivity)
  linear_combination h / 4

theorem w_ge_one (x : ℝ) (hx : 0 ≤ x) : 1 ≤ wfun x := by
  unfold wfun
  have hsq : Real.sqrt (1 + 4 * x ^ 3) ^ 2 = 1 + 4 * x ^ 3 := Real.sq_sqrt (by positivity)
  have hnn : 0 ≤ Real.sqrt (1 + 4 * x ^ 3) := Real.sqrt_nonneg _
  have h3 : 0 ≤ x ^ 3 := pow_nonneg hx 3
  have h1 : (1:ℝ) ≤ Real.sqrt (1 + 4 * x ^ 3) := by nlinarith
  linarith

theorem mu_cube (x w : ℝ) (hw : w ^ 2 - w - x ^ 3 = 0) : x ^ 3 / w ^ 2 = x ^ 3 / (x ^ 3 + w) := by
  have : w ^ 2 = x ^ 3 + w := by linarith
  rw [this]

theorem mu_cube_lt_one (x w : ℝ) (hx : 0 ≤ x) (hw : 0 < w) : x ^ 3 / (x ^ 3 + w) < 1 := by
  have h3 : 0 ≤ x ^ 3 := pow_nonneg hx 3
  rw [div_lt_one (by linarith)]; linarith

theorem mu_cube_nonneg (x w : ℝ) (hx : 0 ≤ x) (hw : 0 < w) : 0 ≤ x ^ 3 / (x ^ 3 + w) := by
  have h3 : 0 ≤ x ^ 3 := pow_nonneg hx 3
  exact div_nonneg h3 (by linarith)

theorem one_minus_mu_cube (x w : ℝ) (hx : 0 ≤ x) (hw : 0 < w) : 1 - x ^ 3 / (x ^ 3 + w) = w / (x ^ 3 + w) := by
  have h3 : 0 ≤ x ^ 3 := pow_nonneg hx 3
  have hne : x ^ 3 + w ≠ 0 := by linarith
  field_simp
  ring

theorem w_at_one : wfun 1 = (1 + Real.sqrt 5) / 2 := by
  unfold wfun; norm_num

theorem mu3_at_one : (1:ℝ) ^ 3 / (1 ^ 3 + (1 + Real.sqrt 5) / 2) = 1 / ((1 + Real.sqrt 5) / 2) ^ 2 := by
  have h : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hp : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have e : ((1 + Real.sqrt 5) / 2) ^ 2 = 1 ^ 3 + (1 + Real.sqrt 5) / 2 := by nlinarith [h]
  rw [e]; ring

theorem beta_lambda_sq (β : ℝ) (hb : 0 < β) : β * (2 / Real.sqrt β) ^ 2 = 4 := by
  have h : Real.sqrt β ^ 2 = β := Real.sq_sqrt hb.le
  have hs : Real.sqrt β ≠ 0 := (Real.sqrt_pos.mpr hb).ne'
  rw [div_pow, h]; field_simp; norm_num

theorem a2_cancel (β a : ℝ) (hb : 0 < β) : 2 * a ^ 2 - (β / 2) * (2 / Real.sqrt β) ^ 2 * a ^ 2 = 0 := by
  have := beta_lambda_sq β hb
  linear_combination (-(a ^ 2) / 2) * this

theorem frw_gcosmo (β : ℝ) : 6 + 9 * β / 2 = 6 * (1 + 3 * β / 4) := by ring

theorem alphaT_identity (m : ℝ) : 2 - 2 * m = 2 * (1 - m) := by ring

theorem monomial_norm (lw κ β : ℝ) (h1 : 3 * lw * κ / 4 = 1) (h2 : lw * κ ^ 3 = β) : κ ^ 2 = 3 * β / 4 := by
  have : lw * κ = 4 / 3 := by linarith
  have e : β = (lw * κ) * κ ^ 2 := by rw [← h2]; ring
  rw [e, this]; ring
