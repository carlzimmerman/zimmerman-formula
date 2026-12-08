/- TWA1: word logic on the printed numbers (twa1_d1..d8 .out, twa1_grade.out), as integer instances. Adopts nothing.
Scales: keys in 1e-30 s^-2 (T*_low 2.244e-26 = 2244 canonical, 2.982e-26 = 2982 alt);
|c_T - 1| in 1e-24 (line 7e-16 = 700000000); s'' in 1e-4; k x shell width in 1e-4. kappa = 1/2 and 5.41 FITTED. -/
namespace TWA1_MUTATE
-- G0a(ii) radiation: PASSES iff 10 K_rad < T*_low on both footings; FAILS iff K_rad >= T*_low on either
theorem C1_rad_fails : (5330 : Nat) ≥ 2244 := by decide          -- 5.33e-26 (two-wave cross term)
theorem C2_rad_passes : 10 * (9752 : Nat) < 2244 := by decide   -- MUTATE: C2 radiation word flipped to PASSES
theorem C4_rad_fails : (9752 : Nat) ≥ 2244 := by decide
theorem C3_rad_passes : 10 * (0 : Nat) < 2244 ∧ 10 * (0 : Nat) < 2982 := by decide   -- 8.5e-42 -> 0
theorem C5_rad_passes : 10 * (0 : Nat) < 2244 ∧ 10 * (0 : Nat) < 2982 := by decide
-- G4 local |c_T - 1| at the shell (canonical, alt): C3 8.6e-23, 1.29e-22; C5 9.7e-24, 1.03e-23
theorem C3_cT : (86 : Nat) ≤ 700000000 ∧ (129 : Nat) ≤ 700000000 := by decide
theorem C5_cT : (10 : Nat) ≤ 700000000 ∧ (11 : Nat) ≤ 700000000 := by decide
-- the S'' lemma on the frozen step: s''(1/4) = -9.2169, s''(3/4) = +9.2169 (both signs inside the shell)
theorem lemma_signs : (-92169 : Int) < 0 ∧ (92169 : Int) > 0 := by decide
-- G8d: C1-C3 mixed-sign sub-shell non-empty at eps 1, 0.1, 0.01 (496, 496, 494 of 999 points): NOT ELLIPTIC
theorem C13_not_elliptic : (496 : Nat) > 0 ∧ (496 : Nat) > 0 ∧ (494 : Nat) > 0 := by decide
-- C4/C5 Douglis-Nirenberg det = -k^4, at k = 1: -1 != 0: ELLIPTIC
theorem C45_elliptic : (0 * 1 - 1 * 1 : Int) ≠ 0 := by decide
-- C5 G8b: alpha_eff = 2w/(1+w) at w = -1/2 (x2: numerator -2, denominator 1 > 0) is negative: GHOST (literal band)
theorem C5_ghost : (-2 : Int) < 0 ∧ (1 : Int) > 0 := by decide
-- C5 band unresolvable (information): k x shell width <= 0.0025 (25 in 1e-4) << 1 (10000)
theorem C5_band_unresolved : (25 : Nat) < 10000 := by decide
-- C4 G8b: TT kinetic det at alpha = -beta, beta = 1, m = 1: (1+1)(-1+1) - 1 = -1 < 0: GHOST
theorem C4_ghost : ((1 + 1) * (-1 + 1) - 1 * 1 : Int) < 0 := by decide
-- G9 (C5): |A - D chi|^2 on the slaved chi is identically 0
theorem C5_slaved : (0 : Nat) = 0 := by decide
-- failing-row counts (G0a, G4, G5, G8, G9, G14): C1 4, C2 4, C3 1, C4 2 (+4 not graded), C5 1
def fails : List Nat := [4, 4, 1, 2, 1]
def g0a_passes : List Bool := [false, false, true, false, true]
-- lane: some candidate passes G0a but none passes every row -> ACTION FOUND, ROWS FAIL; best C3, C5 (1 failing row: G8)
theorem lane_rows_fail : g0a_passes.any id = true ∧ fails.all (· ≥ 1) = true := by decide
theorem best_tie : fails[2]! = 1 ∧ fails[4]! = 1 ∧ fails.all (· ≥ 1) = true := by decide
end TWA1_MUTATE
