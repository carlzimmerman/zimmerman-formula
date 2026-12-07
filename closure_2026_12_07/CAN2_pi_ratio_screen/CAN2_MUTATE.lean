-- MUTATE twin: the alt Cassini row is planted as FAILS (reversed inequality); must exit 1.
/- CAN2: word logic on the printed numbers (can2_numeric.out, can2_symbolic.out), as integer instances. Adopts nothing.
Scales: Q2 in units of 1e-33 s^-2 (line 9.0e-27 = 9000000, pass line 0.9e-27 = 900000); KC in 1e-36 s^-2;
1c shifts in 1e-5 dex (LAW KEPT line 1000, LAW MOVED line 2000); planetary delta g in 1e-21 m/s^2;
|delta v| in 1e-33 (line 7e-16 = 700000000000000000). -/
namespace CAN2_MUTATE
-- item 2a Cassini: the largest Q2 over the c_k bracket, per footing
theorem can_passes : (478 : Nat) ≤ 900000 := by decide            -- 4.777e-28 -> 477.7 (rounded up)
theorem alt_passes : (781 : Nat) ≥ 9000000 := by decide            -- 7.808e-28 -> 780.8 (rounded up)
-- KC: the frozen method on C6's quadratic stiffness is conservative (smallest over c_k >= C6's solved max)
theorem kc_can : (4220 : Nat) ≥ 186 := by decide                   -- 4.22e-33 vs 1.86e-34
theorem kc_alt : (4480 : Nat) ≥ 158 := by decide                   -- 4.48e-33 vs 1.58e-34
-- K2: sigma = 1 reproduces CQ2X1 (31144 vs 31140, alt 34796 vs 34800, in 1e-30) within 1e-3
theorem k2_can : (31144 - 31140 : Nat) * 1000 ≤ 31140 := by decide
theorem k2_alt : (34800 - 34796 : Nat) * 1000 ≤ 34800 := by decide
-- item 2a': planets (Mars 1.21e-18 vs 1.4e-15; Saturn 1.09e-17 vs 7.0e-15), alt footing (the larger)
theorem mars : (1210 : Nat) ≤ 1400000 := by decide
theorem saturn : (10900 : Nat) ≤ 7000000 := by decide
-- item 1c: SMALL SHIFT = not LAW KEPT (max |Delta| 300 dex at DDO064's first point, where the first-order reading
-- fails) and no tercile |median| >= 0.020 dex (max 6.5e-12 dex -> 0 in units 1e-5 dex)
theorem not_kept : (30000000 : Nat) > 1000 := by decide
theorem not_moved : (0 : Nat) < 2000 := by decide
-- item 7d: max |delta v| 1.352e-31 at 10 Hz
theorem cT_local : (136 : Nat) ≤ 700000000000000000 := by decide
-- item 4b counterexample: M = 1, mu_K = 0, K = 1, gamma_L = 1/2, Theta -> 2, k = 1, rho0 = -1:
-- omega^2 = Theta gamma_L k^2 rho0 = -1 < 0 (doubled: 2 * 1 * (-1)); form B (Theta = 0) gives 0.
theorem omega2_neg : (2 * 1 * (-1) : Int) < 0 := by decide
theorem formB_zero : (0 * 1 * (-1) : Int) = 0 := by decide
-- unbounded: the rate at k = 1000 over k = 100 is 1000.0 / 100.0 = 10 > 5 (rows rho0 = -1, mu_K = 0)
theorem unbounded : (10000 : Nat) > 5 * 1000 := by decide
-- final word: items 1 (with a shift), 2, 3, 7 pass; item 4 fails, so FAILS AT 4
def item2 : Bool := decide ((781 : Nat) ≤ 900000) && decide ((478 : Nat) ≤ 900000)
def item4 : Bool := decide ((2 * 1 * (-1) : Int) ≥ 0)
theorem final_fails_at_4 : item2 = true ∧ item4 = false := by decide
end CAN2_MUTATE
