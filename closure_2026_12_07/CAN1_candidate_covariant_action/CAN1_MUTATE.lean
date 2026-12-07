/- CAN1: word logic on the printed numbers (can1_numeric.out, can1_symbolic.out), as integer instances. Adopts nothing.
Scales: Q2 in units of 1e-33 s^-2 (line 9.0e-27 = 9000000, pass line 0.9e-27 = 900000);
1d shifts in 1e-5 dex (LAW KEPT line 1000, LAW MOVED line 2000); |c_T - 1| in 1e-17 (line 7e-16 = 70). -/
namespace CAN1_MUTATE
-- item 2a Cassini
theorem A_can_fails : (31140000 : Nat) ≥ 9000000 := by decide      -- 3.114e-26
theorem A_alt_fails : (34800000 : Nat) ≥ 9000000 := by decide      -- 3.480e-26
theorem B_can_passes : (1468 : Nat) ≥ 9000000 := by decide          -- planted: B fails Cassini
theorem B_alt_passes : (2004 : Nat) ≤ 900000 := by decide          -- 2.004e-30
-- item 1d family B: SMALL SHIFT = not LAW KEPT (max |D| 0.85466 > 0.010) and no tercile |median| >= 0.020 (max 0.00191)
theorem B_not_kept : (85466 : Nat) > 1000 := by decide
theorem B_not_moved : (191 : Nat) < 2000 := by decide
-- item 1d family A: LAW KEPT (max |D| < 1e-5 dex)
theorem A_kept : (0 : Nat) ≤ 1000 := by decide
-- item 7: family A passes (9.668e-25 -> 0 in units 1e-17), family B fails locally (1.498e-14 = 1498)
theorem A_cT_passes : (0 : Nat) ≤ 70 := by decide
theorem B_cT_fails_locally : (1498 : Nat) > 70 := by decide
-- item 4b counterexample: M = 1, theta = 0, mu_K = 0, K = 1, rho0 = -1, k = 1, alpha = 1, S0 = 1:
-- omega^2 = rho0 (alpha k^2 + 1 - S0) / (S0 (alpha k^2 + 1)) = -1/2 < 0; the adopted action (alpha = 0, S0 = 1) gives 0.
theorem omega2_neg : (-1 : Int) * (1 + 1 - 1) < 0 ∧ (1 * (1 + 1) : Int) > 0 := by decide
theorem adopted_zero : (-1 : Int) * (0 + 1 - 1) = 0 := by decide
-- final word: family A first fails at 2, family B first fails at 4, so FAILS AT <item> (no family passes 1-4 and 7)
def famA_passes_2 : Bool := decide ((31140000 : Nat) ≤ 900000)
def famB_passes_4 : Bool := false   -- GRADIENT UNSTABLE (new), by the frozen 4b rule
theorem final_fails : famA_passes_2 = false ∧ famB_passes_4 = false := by decide
end CAN1_MUTATE
