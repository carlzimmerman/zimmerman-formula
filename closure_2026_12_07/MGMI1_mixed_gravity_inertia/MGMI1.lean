/- MGMI1 stage 2 (mgmi1.out). decide on printed numbers only; omega for the exponent identity. Adopts nothing.
Units: S1 residual 1e-15; Delta chi2 0.01; accelerations 1e-16 m/s^2; eta in hundredths.
S1: max |nu_G nu_k / nu - 1| = 2.00e-15 <= 1e-10 (EXACT).
L3 (KiDS lensing RAR, rail): Delta chi2 at eta 0.01 = +8.84 canonical / +7.44 alt > 4 (window empty beyond eta 0).
KL2: eta = 1 Delta chi2 +694.23 / +719.06 > 4.
SS: a - g_N at Earth = a0 = 9.3603e-11 / 1.1312e-10 > bound 3.66e-14 (FAILS UNSCREENED). -/
namespace MGMI1
theorem s1_exponent (e : Int) : (100 - e) + e = 100 := by omega
theorem s1_exact : 2 ≤ 100000 := by decide
theorem l3_canonical_first_step_fails : 884 > 400 := by decide
theorem l3_alt_first_step_fails : 744 > 400 := by decide
theorem kl2_pure_mi_fails : 69423 > 400 ∧ 71906 > 400 := by decide
theorem solar_canonical : 936030 > 366 := by decide
theorem solar_alt : 1131200 > 366 := by decide
end MGMI1
