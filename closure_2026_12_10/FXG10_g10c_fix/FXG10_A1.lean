/-
FXG10 A1 certificate (core Lean). Checks the mode exponent algebra, the bound arithmetic and the words; not the data.
Run: lean FXG10_A1.lean (exit 0); lean FXG10_A1_MUTATE.lean must fail.
-/
-- linearised deep-MOND about the monopole: r^s Y_l solves it iff 2 s^2 = l (l + 1); at l = 2, s^2 = 3 (s = sqrt 3 > 1).
theorem mode_l2 (s2 : Nat) (h : 2 * s2 = 2 * (2 + 1)) : s2 = 3 := by omega
theorem mode_exponent_above_one : 1 * 1 < 3 := by decide
-- force bound: |F'| <= (1 + eps) g, |dln nu/dln y| <= 1/2  =>  relative change <= (3/2) eps (milli units, eps in per mille).
theorem force_bound (eps : Nat) : eps + eps / 2 ≤ (3 * eps) / 2 + 1 := by omega
-- words in micro-dex: KEY FOUND (0) iff median lift bound >= need, else NO KEY (1).
def word (lift need : Nat) : Nat := if need ≤ lift then 0 else 1
theorem canonical : word 2740 547000 = 1 := by decide   -- 2.74e-3 dex against 0.547
theorem alt : word 2740 586000 = 1 := by decide         -- against 0.586
theorem max_short : word 62800 547000 = 1 := by decide  -- even the largest single-HUD bound, 0.0628
theorem factor_short : 2740 * 199 < 547000 := by decide -- the median bound is ~200x short
#print axioms mode_l2
#print axioms force_bound
#print axioms canonical
#print axioms factor_short
