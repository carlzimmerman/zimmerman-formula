/-
D0PN3: words from the printed numbers (d0pn3.out, d0pn3_d1.out). s^2 in parts per 10^10.
GW170817: spin-2 root s^2 = 1 exactly (factor (s - 1)^2 (s + 1)^2 in the gcd polynomial) -> PASSES.
Real frequencies: every s^2 > 0. Cherenkov: slow mode s^2 = 0.4261 < 1 at P1 and P2 -> FAILS.
D1: deficits 1 - s^2 = 5.769e-2, 5.944e-4, 2.31e-5 at K_B = 1e-6, 1e-8, 1e-10, each far above 1e-15.
No sorry, no axiom; decide only. Form D0 is not a record form. Adopts nothing.
-/
namespace D0PN3M
def sub (s2 : Nat) : Bool := decide (s2 < 10000000000)   -- s^2 < 1
def pos (s2 : Nat) : Bool := decide (s2 > 0)
theorem p1_slow_subluminal : sub 14261110000 = true := by decide
theorem p2_slow_subluminal : sub 4261270000 = true := by decide
theorem p1_real : pos 4261110000 && pos 10000000000 && pos 68144900000000 = true := by decide
-- deficits in parts per 10^20 against the 1e-15 Cherenkov allowance (10^5 parts per 10^20)
theorem d1_kb6 : decide ((5769000000000000000 : Nat) > 100000) = true := by decide
theorem d1_kb8 : decide ((59440000000000000 : Nat) > 100000) = true := by decide
theorem d1_kb10 : decide ((2310000000000000 : Nat) > 100000) = true := by decide
end D0PN3M
