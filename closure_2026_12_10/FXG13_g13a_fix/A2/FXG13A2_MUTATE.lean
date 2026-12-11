import Mathlib

namespace FXG13A2

/-- the outer-band lift when the cold part c of a linear band b + c is scaled by lam -/
theorem lift_identity (b c lam : ℝ) (h : b + c ≠ 0) :
    (b + lam * c) / (b + c) = 1 + (c / (b + c)) * (lam - 1) := by
  field_simp
  ring

/-- the uniform cold factor that supplies a lift L, given the cold share f of the band -/
theorem lam_req (L f lam : ℝ) (hf : f ≠ 0) : L = 1 + f * (lam - 1) ↔ lam = 1 + (L - 1) / f := by
  constructor
  · intro h; rw [h]; field_simp; ring
  · intro h; rw [h]; field_simp; ring

/-- the law's phantom mass in units of M_b -/
noncomputable def mph (x : ℝ) : ℝ := Real.sqrt (1 / 4 + x ^ 2) - 1 / 2

theorem mph_bounds (x : ℝ) (hx : 0 ≤ x) : x - 1 / 2 ≤ mph x ∧ mph x ≤ x - 1 := by
  have hs0 : 0 ≤ Real.sqrt (1 / 4 + x ^ 2) := Real.sqrt_nonneg _
  have hs : Real.sqrt (1 / 4 + x ^ 2) ^ 2 = 1 / 4 + x ^ 2 := Real.sq_sqrt (by positivity)
  unfold mph
  constructor
  · nlinarith
  · nlinarith

theorem mph_mono (a b : ℝ) (ha : 0 ≤ a) (hab : a < b) : mph a < mph b := by
  unfold mph
  have : 1 / 4 + a ^ 2 < 1 / 4 + b ^ 2 := by nlinarith
  have := Real.sqrt_lt_sqrt (by positivity) this
  linarith

/-- enclosed fraction of a uniform shell [a, b] -/
noncomputable def frac (r a b : ℝ) : ℝ := max 0 (min 1 ((r ^ 3 - a ^ 3) / (b ^ 3 - a ^ 3)))

theorem frac_one (r a b : ℝ) (ha : 0 ≤ a) (hab : a < b) (hr : b ≤ r) : frac r a b = 1 := by
  have h3 : a ^ 3 < b ^ 3 := by
    exact pow_lt_pow_left₀ hab ha (by norm_num)
  have h4 : b ^ 3 ≤ r ^ 3 := pow_le_pow_left₀ (le_trans ha (le_of_lt hab)) hr 3
  have hd : 0 < b ^ 3 - a ^ 3 := by linarith
  have h1 : 1 ≤ (r ^ 3 - a ^ 3) / (b ^ 3 - a ^ 3) := by
    rw [le_div_iff₀ hd]; linarith
  unfold frac
  rw [min_eq_left h1]
  norm_num

/-- the A_charge class is compensated: the lobe-minus-deficit carries zero net charge at r ≥ rc -/
theorem compensated_zero (r r1 r2 rc : ℝ) (h0 : 0 ≤ r1) (h12 : r1 < r2) (h2c : r2 < rc) (hr : rc ≤ r) :
    frac r r1 r2 - frac r r2 rc = 0 := by
  rw [frac_one r r1 r2 h0 h12 (le_trans (le_of_lt h2c) hr), frac_one r r2 rc (le_trans h0 (le_of_lt h12)) h2c hr]
  ring

/-- the class no-go: G13a's window [0.3966, 0.5236] and G11a's [2, ∞) share no amplitude -/
theorem windows_disjoint : ¬ ∃ A : ℝ, (0.3966 ≤ A ∧ A ≤ 0.5236) ∧ 2 ≤ A := by
  rintro ⟨A, ⟨_, h⟩, h2⟩
  norm_num at h
  linarith

end FXG13A2

namespace FXG13A2N
-- integers are micro-units (x 1e6) of the numbers in fxg13a2.json
def keys_pass_base : Nat := 12
def zU_canonical_0p034_h0672 : Int := 583628
def zU_canonical_0p034_h0686 : Int := 274097
theorem g13a_line_passes_canonical_0p034 : -2000000 ≤ zU_canonical_0p034_h0672 ∧ zU_canonical_0p034_h0672 ≤ 2000000 ∧ -2000000 ≤ zU_canonical_0p034_h0686 ∧ zU_canonical_0p034_h0686 ≤ 2000000 := by decide
def zU_canonical_0p0615_h0672 : Int := 395260
def zU_canonical_0p0615_h0686 : Int := 92394
theorem g13a_line_passes_canonical_0p0615 : -2000000 ≤ zU_canonical_0p0615_h0672 ∧ zU_canonical_0p0615_h0672 ≤ 2000000 ∧ -2000000 ≤ zU_canonical_0p0615_h0686 ∧ zU_canonical_0p0615_h0686 ≤ 2000000 := by decide
def LU_canonical : Int := 1433143
def Lreq_canonical : Int := 1272733
def Lhi_canonical : Int := 1725752
-- U's lift is above the centre-line demand and inside the |Z| <= 2 window
theorem lift_inside_window_canonical : Lreq_canonical < LU_canonical ∧ LU_canonical < Lhi_canonical := by decide
def lamU_canonical : Int := 5078323
def lamreq_canonical : Int := 1327859
theorem charge_factor_overshoots_canonical : lamreq_canonical < lamU_canonical := by decide
def xcop_absmean_canonical : Int := 191755
theorem xcop_fails_canonical : 50000 < xcop_absmean_canonical := by decide
def keys_pass_U_canonical : Nat := 9
theorem other_keys_broken_canonical : keys_pass_U_canonical < keys_pass_base := by decide
def zU_alt_0p034_h0672 : Int := -715978
def zU_alt_0p034_h0686 : Int := -973643
theorem g13a_line_passes_alt_0p034 : -2000000 ≤ zU_alt_0p034_h0672 ∧ zU_alt_0p034_h0672 ≤ 2000000 ∧ -2000000 ≤ zU_alt_0p034_h0686 ∧ zU_alt_0p034_h0686 ≤ 2000000 := by decide
def zU_alt_0p0615_h0672 : Int := -924603
def zU_alt_0p0615_h0686 : Int := -1174643
theorem g13a_line_passes_alt_0p0615 : -2000000 ≤ zU_alt_0p0615_h0672 ∧ zU_alt_0p0615_h0672 ≤ 2000000 ∧ -2000000 ≤ zU_alt_0p0615_h0686 ∧ zU_alt_0p0615_h0686 ≤ 2000000 := by decide
def LU_alt : Int := 1601894
def Lreq_alt : Int := 1247001
def Lhi_alt : Int := 1724386
-- U's lift is above the centre-line demand and inside the |Z| <= 2 window
theorem lift_inside_window_alt : Lreq_alt < LU_alt ∧ LU_alt < Lhi_alt := by decide
def lamU_alt : Int := 5595761
def lamreq_alt : Int := 1297125
theorem charge_factor_overshoots_alt : lamreq_alt < lamU_alt := by decide
def xcop_absmean_alt : Int := 134241
theorem xcop_fails_alt : 50000 < xcop_absmean_alt := by decide
def keys_pass_U_alt : Nat := 7
theorem other_keys_broken_alt : keys_pass_U_alt < keys_pass_base := by decide
def u_bin2 : Int := 1876502
def d_bin2 : Int := 1801000
-- G11a bins 2-4: U's Mph(x_ta)/X within 5 % of the demand 1 + q (canonical)
theorem g11a_bin2_matched : 100 * (u_bin2 - d_bin2) ≤ 5 * d_bin2 ∧ 100 * (d_bin2 - u_bin2) ≤ 5 * d_bin2 := by decide
def u_bin3 : Int := 1737246
def d_bin3 : Int := 1740000
-- G11a bins 2-4: U's Mph(x_ta)/X within 5 % of the demand 1 + q (canonical)
theorem g11a_bin3_matched : 100 * (u_bin3 - d_bin3) ≤ 5 * d_bin3 ∧ 100 * (d_bin3 - u_bin3) ≤ 5 * d_bin3 := by decide
def u_bin4 : Int := 1608278
def d_bin4 : Int := 1676000
-- G11a bins 2-4: U's Mph(x_ta)/X within 5 % of the demand 1 + q (canonical)
theorem g11a_bin4_matched : 100 * (u_bin4 - d_bin4) ≤ 5 * d_bin4 ∧ 100 * (d_bin4 - u_bin4) ≤ 5 * d_bin4 := by decide
-- the card is not changed here: 10 / 4 / 2 / 1
def passes : Nat := 10
def fails : Nat := 4
theorem card_unchanged : passes = 10 ∧ fails = 4 := by decide
end FXG13A2N

#print axioms FXG13A2.lift_identity
#print axioms FXG13A2.lam_req
#print axioms FXG13A2.mph_bounds
#print axioms FXG13A2.mph_mono
#print axioms FXG13A2.compensated_zero
#print axioms FXG13A2.windows_disjoint
#print axioms FXG13A2N.g13a_line_passes_canonical_0p034
#print axioms FXG13A2N.g13a_line_passes_alt_0p034
#print axioms FXG13A2N.lift_inside_window_canonical
#print axioms FXG13A2N.xcop_fails_alt
#print axioms FXG13A2N.other_keys_broken_canonical
#print axioms FXG13A2N.g11a_bin3_matched
#print axioms FXG13A2N.card_unchanged
