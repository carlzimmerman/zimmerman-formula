/-
L3K1 MUTATE twin: wrong versions of L3K1.lean's statements. Every theorem must fail to compile (exit 1).
  root with the wrong sign (w^2 + w - x^3 = 0); lambda = 1/sqrt beta (beta lambda^2 = 4 broken);
  mu(1)^3 = 1/phi (wrong power); G_cosmo with 3 beta/2; the monomial normalisation with kappa^2 = beta.
-/
import Mathlib

noncomputable def wfun (x : ℝ) : ℝ := (1 + Real.sqrt (1 + 4 * x ^ 3)) / 2

theorem w_root_wrong (x : ℝ) (hx : 0 ≤ x) : wfun x ^ 2 + wfun x - x ^ 3 = 0 := by
  unfold wfun
  have h : Real.sqrt (1 + 4 * x ^ 3) ^ 2 = 1 + 4 * x ^ 3 := Real.sq_sqrt (by positivity)
  linear_combination h / 4

theorem beta_lambda_wrong (β : ℝ) (hb : 0 < β) : β * (1 / Real.sqrt β) ^ 2 = 4 := by
  have h : Real.sqrt β ^ 2 = β := Real.sq_sqrt hb.le
  rw [div_pow, h]; field_simp

theorem mu3_at_one_wrong : (1:ℝ) ^ 3 / (1 ^ 3 + (1 + Real.sqrt 5) / 2) = 1 / ((1 + Real.sqrt 5) / 2) := by
  have h : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  field_simp; nlinarith [h]

theorem frw_wrong (β : ℝ) : 6 + 9 * β / 2 = 6 * (1 + 3 * β / 2) := by ring

theorem monomial_wrong (lw κ β : ℝ) (h1 : 3 * lw * κ / 4 = 1) (h2 : lw * κ ^ 3 = β) : κ ^ 2 = β := by
  have : lw * κ = 4 / 3 := by linarith
  have e : β = (lw * κ) * κ ^ 2 := by rw [← h2]; ring
  rw [e, this]; ring
