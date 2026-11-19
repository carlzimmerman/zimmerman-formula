/-
LTP1 mutation twin: each theorem is a false variant of LTP1.lean (a sign, a factor or an inequality changed) and must FAIL.
-/
import Mathlib

open Real

-- M1: the negative root does not solve the law for gN, a0 > 0
theorem ltp1_M1 (gN a0 : ℝ) (hg : 0 ≤ gN) (ha : 0 ≤ a0) :
    let g := (gN - sqrt (gN ^ 2 + 4 * gN * a0)) / 2
    g ^ 2 = gN * (g + 2 * a0) := by
  intro g
  have h0 : 0 ≤ gN ^ 2 + 4 * gN * a0 := by positivity
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt h0
  simp only [g]
  nlinarith [hs]

-- M2: Delta Sigma of the isothermal sphere is not 2 pi A / R
theorem ltp1_M2 (A R : ℝ) (hR : R ≠ 0) :
    2 * π * A / R - π * A / R = 2 * π * A / R := by
  ring

-- M3: sqrt(b^2 M) is not b^2 sqrt(M)
theorem ltp1_M3 (b M : ℝ) (hb : 0 ≤ b) :
    sqrt (b ^ 2 * M) = b ^ 2 * sqrt M := by
  rw [sqrt_mul (sq_nonneg b), sqrt_sq hb]

-- M4: the minimum is not -b^2 / (2 a)
theorem ltp1_M4 (a b A : ℝ) (ha : 0 < a) :
    a * A ^ 2 - 2 * b * A ≥ -(b ^ 2) / (2 * a) := by
  have key : a * (a * A ^ 2 - 2 * b * A) + b ^ 2 ≥ 0 := by nlinarith [sq_nonneg (a * A - b)]
  rw [ge_iff_le, div_le_iff₀ (by linarith)]
  nlinarith [key]

-- M5: verdict logic with the wrong edge (A + 2 s > hi does not exclude overlap)
theorem ltp1_M5 (A s lo hi : ℝ) (hlohi : lo ≤ hi) (h : A + 2 * s > hi) :
    ¬ (∃ y, A - 2 * s ≤ y ∧ y ≤ A + 2 * s ∧ lo ≤ y ∧ y ≤ hi) := by
  rintro ⟨y, h1, _, _, h4⟩
  linarith

-- M6: the enclosed-mass ratio is not (1 + sqrt(1 + 2 x^2)) / 2
theorem ltp1_M6 (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    let gN := a0 / x ^ 2
    ((gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2) / gN = (1 + sqrt (1 + 2 * x ^ 2)) / 2 := by
  intro gN
  have hx2 : 0 < x ^ 2 := by positivity
  have hgN : 0 < gN := div_pos ha hx2
  have hin : gN ^ 2 + 4 * gN * a0 = gN ^ 2 * (1 + 4 * x ^ 2) := by
    simp only [gN]; field_simp; ring
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) = gN * sqrt (1 + 4 * x ^ 2) := by
    rw [hin, sqrt_mul (sq_nonneg gN), sqrt_sq hgN.le]
  rw [hs]
  field_simp
  ring
