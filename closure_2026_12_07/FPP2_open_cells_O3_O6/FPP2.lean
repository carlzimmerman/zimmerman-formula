/- FPP2 (fpp2.out, fpp2_d1.out). decide on printed numbers; omega for the lensing identity. Adopts nothing.
O3: Phi = Phi_N - U/2, Psi = Phi_N + U/2 for any R-channel U (sympy), so Phi + Psi = 2 Phi_N (here in units of U/2).
O3b explicit-metric / U-term ratio max 1.12e-6 <= 1e-3 (units 1e-8).
O4: carried MGMI1 rows: eta = 1 Delta chi2 +694.23 / +719.06 > 4; eta = 0.01 +8.84 / +7.44 > 4 (units 0.01).
    Randers light deflection from b / law boost max 1.035e-6 < 1e-3 (units 1e-9).
O5a: law excess / Lambda term at 50 kpc = 3978 / 4421 > 10.
O6a (frozen grid): R6 = 0.0208 / 0.0220 > 0.01 (units 1e-4). O6b: R6 = 0.6598 / 0.6620 > 0.01.
D1 (post result, information): all-space R6 = 0.0047 / 0.0049 < 0.01. -/
namespace FPP2
theorem o3_lensing_identity (pN u : Int) : (2 * pN - u) + (2 * pN + u) = 4 * pN := by omega
theorem o3b_explicit_small : 112 ≤ 100000 := by decide
theorem o4_kids_pure_newtonian_lensing : 69423 > 400 ∧ 71906 > 400 := by decide
theorem o4_kids_first_share : 884 > 400 ∧ 744 > 400 := by decide
theorem o4b_randers_light_on_a : 1035 < 1000000 := by decide
theorem o5a_vacuum_gr : 3978 > 10 ∧ 4421 > 10 := by decide
theorem o6a_frozen_grid : 208 > 100 ∧ 220 > 100 := by decide
theorem o6b_self_force : 6598 > 100 ∧ 6620 > 100 := by decide
theorem d1_all_space_below_line : 47 < 100 ∧ 49 < 100 := by decide
end FPP2
