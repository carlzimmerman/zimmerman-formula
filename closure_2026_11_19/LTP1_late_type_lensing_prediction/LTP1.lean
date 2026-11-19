/-
LTP1 algebra certificate (2026-11-19). Certifies algebra used by the sealed late-type lensing prediction, not physics,
not any number, not any label.
  T1  the law's positive root solves g^2 = gN (g + a0)
  T2  isothermal sphere rho = A / r^2: mean Sigma inside R minus Sigma(R) equals pi A / R
  T3  sqrt scaling: sqrt(b^2 M) = b sqrt(M) for b >= 0 (deep-regime amplitude shift from a mass shift)
  T4  the one-parameter amplitude estimator: a A^2 - 2 b A >= -b^2 / a for a > 0 (minimum at A = b / a)
  T5  verdict logic: if A - 2 s > hi then the interval [A - 2 s, A + 2 s] misses [lo, hi]
  T6  enclosed-mass ratio: with gN = a0 / x^2, g / gN = (1 + sqrt(1 + 4 x^2)) / 2
-/
import Mathlib

open Real

theorem ltp1_T1 (gN a0 : ℝ) (hg : 0 ≤ gN) (ha : 0 ≤ a0) :
    let g := (gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2
    g ^ 2 = gN * (g + a0) := by
  intro g
  have h0 : 0 ≤ gN ^ 2 + 4 * gN * a0 := by positivity
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt h0
  simp only [g]
  nlinarith [hs]

theorem ltp1_T2 (A R : ℝ) (_hR : R ≠ 0) :
    2 * π * A / R - π * A / R = π * A / R := by
  ring

theorem ltp1_T3 (b M : ℝ) (hb : 0 ≤ b) :
    sqrt (b ^ 2 * M) = b * sqrt M := by
  rw [sqrt_mul (sq_nonneg b), sqrt_sq hb]

theorem ltp1_T4 (a b A : ℝ) (ha : 0 < a) :
    a * A ^ 2 - 2 * b * A ≥ -(b ^ 2) / a := by
  have key : a * (a * A ^ 2 - 2 * b * A) + b ^ 2 ≥ 0 := by nlinarith [sq_nonneg (a * A - b)]
  have : -(b ^ 2) / a = (-(b ^ 2)) * (1 / a) := by ring
  rw [ge_iff_le, div_le_iff₀ ha]
  nlinarith [key]

theorem ltp1_T5 (A s lo hi : ℝ) (_hlohi : lo ≤ hi) (h : A - 2 * s > hi) :
    ¬ (∃ y, A - 2 * s ≤ y ∧ y ≤ A + 2 * s ∧ lo ≤ y ∧ y ≤ hi) := by
  rintro ⟨y, h1, _, _, h4⟩
  linarith

theorem ltp1_T6 (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    let gN := a0 / x ^ 2
    ((gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2) / gN = (1 + sqrt (1 + 4 * x ^ 2)) / 2 := by
  intro gN
  have hx2 : 0 < x ^ 2 := by positivity
  have hgN : 0 < gN := div_pos ha hx2
  have hin : gN ^ 2 + 4 * gN * a0 = gN ^ 2 * (1 + 4 * x ^ 2) := by
    simp only [gN]; field_simp
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) = gN * sqrt (1 + 4 * x ^ 2) := by
    rw [hin, sqrt_mul (sq_nonneg gN), sqrt_sq hgN.le]
  rw [hs]
  field_simp
