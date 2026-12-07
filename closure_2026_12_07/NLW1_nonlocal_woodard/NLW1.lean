/- NLW1 (nlw1.out, nlw1_k1info.out). decide only, on scaled naturals. Adopts nothing. kappa = 1/2 FITTED.
Residuals in 1e-17 (line 1e-8 = 10^9). dex in 1e-3 (lines 0.05 = 50, 0.1 = 100). Zc in 1e-3. Q2 in 1e-29 s^-2
(Hees line 9.0e-27 = 900). -/
namespace NLW1
-- (i)(b) the law is admissible: Plummer residual 4.22e-15 / 6.55e-15 <= 1e-8 (sympy identities printed True)
theorem i_plummer : 422 ≤ 1000000000 ∧ 655 ≤ 1000000000 := by decide
-- (i)(a) the paper's own f is another interpolation: 0.1051 dex > 0.05 at y = 2.19
theorem i_paper_other : 105 > 50 := by decide
-- (ii-a) Zc(0) = 1.978 / 1.354 > 0, so (D1) mu_eff = 0 at x* = sqrt(Zc)/2: NOT WELL-POSED -> LAW LOST TODAY;
--        information: largest-root dex at y = 0.1, E1 / E2: 0.290 / 0.290 (canonical), 0.219 / 0.219 (alt) > 0.1
theorem iia_zc_positive : 1978 > 0 ∧ 1354 > 0 := by decide
theorem iia_info : 290 > 100 ∧ 219 > 100 := by decide
-- (ii-b) z = 0.5: Zc 63.06 / 43.18; |dex| at y = 0.1: E1 578, E2 471 (canonical); 948 largest root (alt)
theorem iib_drift : 578 > 100 ∧ 471 > 100 ∧ 948 > 100 := by decide
-- (iii) the law's static limit (CQ2X1 mu_1): Q2 3.114e-26 / 3.480e-26 > 9.0e-27; info DW's f 1.901e-26 / 2.547e-26
theorem iii_fails : 3114 > 900 ∧ 3480 > 900 := by decide
theorem iii_dw_info : 1901 > 900 ∧ 2547 > 900 := by decide
-- K1a miss is a mis-specified control; Zc(0) stays > 0 on every cosmology tried (3.381 / 2.507 canonical)
theorem k1_robust : 3381 > 0 ∧ 2507 > 0 ∧ 2315 > 0 ∧ 1717 > 0 := by decide
-- final: (i) passes, (ii) fails first
theorem final_fails_at_ii : (422 ≤ 1000000000) ∧ 1978 > 0 ∧ 578 > 100 := by decide
end NLW1
