/- FXG10 A1 MUTATE twin: planted false claims; must FAIL (exit 1).
M1: l = 2 mode with s^2 = 4 (the Newtonian r^2 claimed for deep-MOND). M2: canonical word claimed KEY FOUND. -/
theorem m1 (s2 : Nat) (h : 2 * s2 = 2 * (2 + 1)) : s2 = 4 := by omega
def word (lift need : Nat) : Nat := if need ≤ lift then 0 else 1
theorem m2 : word 2740 547000 = 0 := by decide
