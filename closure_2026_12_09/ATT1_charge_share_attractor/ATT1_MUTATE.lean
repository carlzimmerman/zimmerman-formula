import Mathlib
-- MUTANT: planted wrong matter-era scaling value Omega = 4/lam^2; must FAIL to compile.
-- ATT1 fixed-point algebra (Mathlib; `lake env lean` in fable_independent_2026/lean_2026).
-- Checks the algebra, not the cosmological numbers.

-- CLW scaling point at w = 0: with s^2 = 3/2 and x = y = s/lam, both autonomous equations vanish.
theorem clw_w0_x (lam s x : ℝ) (hl : lam ≠ 0) (hs : s ^ 2 = 3 / 2) (hx : x = s / lam) :
    -3 * x + lam * s * x ^ 2 + (3 / 2) * x * (2 * x ^ 2 + (1 - x ^ 2 - x ^ 2)) = 0 := by
  have key : lam * s * x = 3 / 2 := by
    have e : lam * s * (s / lam) = s ^ 2 := by field_simp
    rw [hx, e, hs]
  linear_combination x * key

theorem clw_w0_y (lam s x : ℝ) (hl : lam ≠ 0) (hs : s ^ 2 = 3 / 2) (hx : x = s / lam) :
    -lam * s * x * x + (3 / 2) * x * (2 * x ^ 2 + (1 - x ^ 2 - x ^ 2)) = 0 := by
  have key : lam * s * x = 3 / 2 := by
    have e : lam * s * (s / lam) = s ^ 2 := by field_simp
    rw [hx, e, hs]
  linear_combination (-x) * key

-- Omega_phi = x^2 + y^2 = 3 / lam^2 at that point.
theorem clw_w0_omega_MUTANT (lam s : ℝ) (hs : s ^ 2 = 3 / 2) :
    2 * (s / lam) ^ 2 = 4 / lam ^ 2 := by
  rw [div_pow, hs]; ring

-- The matter-era ratio r = Omega/(1 - Omega) = 3/(L - 3), L = lam^2 > 3.
theorem ratio_formula (L : ℝ) (hL : 3 < L) : (3 / L) / (1 - 3 / L) = 3 / (L - 3) := by
  have h0 : L ≠ 0 := by linarith
  have h1 : L - 3 ≠ 0 := by linarith
  field_simp

-- r > 3 exactly when L < 4 (the measured share needs lam^2 < 4) ...
theorem ratio_gt_three_iff (L : ℝ) (hL : 3 < L) : 3 < 3 / (L - 3) ↔ L < 4 := by
  rw [lt_div_iff₀ (by linarith)]
  constructor <;> intro h <;> linarith

-- ... while a radiation-era scaling point (Omega = 4/L < 1) exists only for L > 4.
theorem radiation_scaling_iff (L : ℝ) (hL : 0 < L) : 4 / L < 1 ↔ 4 < L := by
  rw [div_lt_one hL]

-- Hence no lam gives both the measured share (r > 3) and a radiation-era scaling point.
theorem no_lam_both (L : ℝ) (hL : 3 < L) : ¬ (3 < 3 / (L - 3) ∧ 4 / L < 1) := by
  rintro ⟨h1, h2⟩
  have a := (ratio_gt_three_iff L hL).mp h1
  have b := (radiation_scaling_iff L (by linarith)).mp h2
  linarith

-- F2: with baryons uncoupled the ratio obeys d ln r/dN = sqrt6 C x (no r on the right side).
theorem f2_ratio_rate (C x h r6 : ℝ) :
    ((-3 + r6 * C * x + 2 * h) - (-3 + 2 * h)) = r6 * C * x := by ring

-- F3: r* = g_b/g_d is a fixed point of dr/dN = (1+r)(g_b - g_d r), with slope -g_d(1+r*) < 0.
theorem f3_fixed (gb gd : ℝ) (hd : gd ≠ 0) : (1 + gb / gd) * (gb - gd * (gb / gd)) = 0 := by
  field_simp; ring

theorem f3_slope_neg (gb gd : ℝ) (hd : 0 < gd) (hb : 0 < gb) :
    (gb - gd * (gb / gd)) - gd * (1 + gb / gd) < 0 := by
  have : gb - gd * (gb / gd) = 0 := by field_simp; ring
  rw [this]
  have : 0 < 1 + gb / gd := by positivity
  nlinarith

-- F3 at the nucleon-stability bound g_b <= 1.46e-19 (r* = 5.407): relaxation takes > 1e18 e-folds.
theorem f3_relax_slow :
    (10 : ℝ) ^ 18 < 1 / (((146 : ℝ) / 10 ^ 21 / (5407 / 1000)) * (1 + 5407 / 1000)) := by
  norm_num

-- Lane bookkeeping. Codes: 0 DERIVES, 1 LANDS BUT FAILS HEALTH OR CMB, 2 NUMEROLOGY-LEVEL, 3 NO ATTRACTOR LANDS.
-- Families F1, F1b, F1c, F2, F3, F4, F5, F6.
def words : List Nat := [3, 1, 1, 3, 1, 3, 3, 3]
def laneWord : Nat := words.foldl min 3
theorem lane_word_is_lands_but_fails : laneWord = 1 := by decide
theorem none_derives : words.all (fun w => w != 0) = true := by decide
