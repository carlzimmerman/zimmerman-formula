-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/- PA12 D1 MUTATED copy (a DS2 row claimed under the line); must fail. PA12 D1 certificate (POST RESULT departure): integer facts from pa12_d1_A.out / .json, checked by `decide`. Adopts nothing. -/
-- new T6: S = 0.07006 dex >= 0.03 (units 1e-5, rounded down); MUTATE sigma x 1 gives S = 0 < 0.03
theorem t6_new : 3000 ≤ 7005 ∧ 0 < 3000 := by decide
-- old T6 stays failed: 100 * 98626 < 105 * 96783 (1.9 % move)
theorem t6_old_fails : 100 * 98626 < 105 * 96783 := by decide
-- MC solved share on every DS2 row >= 99 % (worst 99.822 %, units 1e-3 %)
theorem t2_mc : 99000 ≤ 99822 := by decide
-- no DS2 row passes: lowest zero-scatter free rms 0.091200 and lowest MC median free rms 0.099141 exceed 0.066000 (units 1e-6, rounded down)
theorem no_row_passes : 91200 ≤ 66000 ∧ 66000 < 99141 := by decide
-- MC pass fraction 0 of 20 draws in every DS2 row, under G* and under T2.SPARC alone
theorem mc_zero : (0 : Nat) * 20 < 1 := by decide
