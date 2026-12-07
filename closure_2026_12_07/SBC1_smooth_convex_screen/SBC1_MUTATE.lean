/- SBC1: word logic on the printed numbers (sbc1.out), as integer instances. Adopts nothing. kappa = 1/2 FITTED.
Scales: Q2 in 1e-36 s^-2 (pass line 0.9e-27 = 900000000, line 9.0e-27 = 9000000000); |dv| in 1e-33 (line 7e-16 =
700000000000000000); planet fractions in 1e-3 of the bound (line 1000).
Item 1b: the soft-side symbol c^2/(gamma_L b) = q g''(q), g''(q) = q^4 (15 + q^8)/(1 + q^4)^3 at c_G = 1/4. -/
namespace SBC1_MUTATE
-- 1a: g'' numerator 2 u^4 (u^8 + 15) is positive at any nonzero integer instance (here u = -1, u = 2)
theorem gpp_num_pos_m1 : 2 * (-1 : Int)^4 * ((-1 : Int)^8 + 15) > 0 := by decide
theorem gpp_num_pos_2 : 2 * (2 : Int)^4 * ((2 : Int)^8 + 15) > 0 := by decide
-- 1b: at q = -1 (s0 = -b, rho_d = 0): c^2/(gamma_L b) = q * q^4 (15 + q^8) / (1 + q^4)^3 = -1 * 16 / 8 = -2 < 0
theorem c2_num_neg : (-1 : Int) * ((-1 : Int)^4 * (15 + (-1 : Int)^8)) ≥ 0 := by decide  -- PLANTED: soft side hyperbolic
theorem c2_den_pos : (1 + (-1 : Int)^4)^3 > 0 := by decide
theorem c2_value : (-1 : Int) * ((-1 : Int)^4 * (15 + (-1 : Int)^8)) = -2 * (1 + (-1 : Int)^4)^3 := by decide
-- the adopted one-sided blend has f = 0 for q <= 0, so its soft-side symbol is 0 (not negative)
theorem blend_soft_zero : (-1 : Int) * 0 = 0 := by decide
-- item 2: max |dv| 3.156e-31 (alt) <= 7e-16
theorem cT_passes : (316 : Nat) ≤ 700000000000000000 := by decide
-- item 5, b1: Q2 1.646e-34 / 1.398e-34 <= 0.9e-27; eps 1.819e-19 / 5.125e-19 <= 1e-6 (units 1e-20: 19, 52 <= 1e14)
theorem b1_q2_can : (165 : Nat) ≤ 900000000 := by decide
theorem b1_q2_alt : (140 : Nat) ≤ 900000000 := by decide
theorem b1_eps : (52 : Nat) ≤ 100000000000000 := by decide
-- item 5, b2 bracket upper ends 1.13e-30 / 1.12e-30 <= 0.9e-27
theorem b2_q2hi_can : (1130000 : Nat) ≤ 900000000 := by decide
theorem b2_q2hi_alt : (1120000 : Nat) ≤ 900000000 := by decide
-- planets: Mars 0.159, Saturn 0.032 of their bounds (worst over b and footings)
theorem mars : (159 : Nat) ≤ 1000 := by decide
theorem saturn : (32 : Nat) ≤ 1000 := by decide
-- item 6: Newtonian points (Delta <= -0.3 dex) b1 2, b2 1 > 0 -> FAILS AT 6 as a reading; as frozen item 6 is GRADER FAILED (K5, D3)
theorem sparc_b1_fails : (2 : Nat) > 0 := by decide
theorem sparc_b2_fails : (1 : Nat) > 0 := by decide
-- final word: item 1 fails (1b c^2 < 0), so FAILS AT 1 on both b, whatever items 2-6 read
def item1_passes : Bool := decide ((-2 : Int) ≥ 0)
theorem final_fails_at_1 : item1_passes = true := by decide  -- PLANTED
end SBC1_MUTATE
