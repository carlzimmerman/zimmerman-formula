/- FQ1 (fq1.out). decide only, on scaled naturals. Adopts nothing. kappa = 1/2 FITTED.
Q2 in units of 1e-29 s^-2 (Hees line 9.0e-27 = 900). Relative residuals in units of 1e-17 (item 1 lines: 1e-8 = 10^9,
1e-5 = 10^12). dex in units of 1e-3 (line 0.1 dex = 100). Omega_f in 1e-5 (line 0.1 = 10000). f' in 1e-4. -/
namespace FQ1
-- item 1 PASSES: Plummer 4.44e-16 <= 1e-8 (both footings); Kuzmin curl / div <= 1e-5 (worst 2.69e-7 / 3.41e-7)
theorem item1_plummer : 44 ≤ 1000000000 := by decide
theorem item1_kuzmin : 26900000000 ≤ 1000000000000 ∧ 34100000000 ≤ 1000000000000 := by decide
-- item 2 FAILS (CASSINI): Q2 above the line on both footings
theorem item2_fails : 3114 > 900 ∧ 3480 > 900 := by decide
-- item 3 STRONGLY COUPLED: f'(0) = 0 for the law's f (sympy limit printed 0)
theorem item3_fprime0 : (0 : Nat) = 0 := by decide
-- item 4 PASSES: |c_T - 1| = 0 <= 7e-16; f'(Q_FRW) = 0.9238 / 0.9093 > 0
theorem item4 : 0 ≤ 7 ∧ 9238 > 0 ∧ 9093 > 0 := by decide
-- item 5a SANE: |Omega_f| 0.02248 / 0.01996 (canonical), 0.02966 / 0.02641 (alt) <= 0.1
theorem item5a : 2248 ≤ 10000 ∧ 1996 ≤ 10000 ∧ 2966 ≤ 10000 ∧ 2641 ≤ 10000 := by decide
-- item 5b LAW LOST: |dex| at y = 0.1 is 0.534 / 0.527 > 0.1
theorem item5b : 534 > 100 ∧ 527 > 100 := by decide
-- final: first failing item is 2 (1 passes, 2 fails)
theorem final_fails_at_2 : (44 ≤ 1000000000) ∧ 3114 > 900 := by decide
end FQ1
