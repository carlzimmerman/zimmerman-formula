-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/- PA14 certificate: integer facts from pa14.json / pa14_D1.json / pa14_MUTATE.json. rms in units of 1e-4 rounded toward
   the passing side (so a fail stays a fail), U in units of 1e-2, lambda in units of 1e-4. Line 0.0660 = 660;
   U window [0.50, 0.80] = [50, 80]. Checked by `decide`. Adopts nothing. -/
namespace PA14
-- Frozen K3 missed: 1.5048e-4 relative against 1e-9 (units 1e-13): 1504877440 > 10000.
theorem frozen_K3_missed : 1504877440 > 10000 := by decide
-- K1 (b): first caustic 0.36361 within 0.364 +- 0.010 (units 1e-5): |36361 - 36400| <= 1000.
theorem K1_caustic : 36400 - 36361 ≤ 1000 := by decide
-- K1 (a): innermost local slope 0.7221 within 0.75 +- 0.04, and rising inward 7221 > 7105 > 6949 (units 1e-4).
theorem K1_slope : 7500 - 7221 ≤ 400 ∧ 7221 > 7105 ∧ 7105 > 6949 := by decide
-- K2: 0.00184 dex <= 0.01 (units 1e-5).
theorem K2 : 184 ≤ 1000 := by decide
-- K4 planted pass: free 0.0204 (rounded up 205) <= 660, U 50 in window, fixed 0.0209 (209) <= 660.
theorem K4_pass : 205 ≤ 660 ∧ 50 ≤ 50 ∧ 50 ≤ 80 ∧ 209 ≤ 660 := by decide
-- K4 planted fail: free 0.0762 > 660, U 30 < 50, fixed 0.1917 > 660.
theorem K4_fail : 762 > 660 ∧ 30 < 50 ∧ 1917 > 660 := by decide
-- Twins move the TA free rms by 18.3 %, 8.2 %, 41.6 % (units 0.1 %) against 5 %: 3 of 3 bite.
theorem twins_bite : 183 ≥ 50 ∧ 82 ≥ 50 ∧ 416 ≥ 50 := by decide
-- TA (via D1, same as frozen): free 0.1538 > 660, U 100 > 80, fixed 0.2618 > 660: FAILS G* on every part.
theorem TA_fails : 1538 > 660 ∧ 100 > 80 ∧ 2618 > 660 := by decide
-- C1 via D1: free 0.1403 > 660, U 82 > 80, fixed 0.2172 > 660: FAILS G* on every part.
theorem C1_fails : 1403 > 660 ∧ 82 > 80 ∧ 2172 > 660 := by decide
-- Form B on G* (PA12, reproduced by K0): free passes, fixed fails, canonical 507 / 1195, alt 516 / 1056.
theorem formB_gstar : 507 ≤ 660 ∧ 1195 > 660 ∧ 516 ≤ 660 ∧ 1056 > 660 := by decide
-- POST HOC: the best global multiplier on M_ta still reads free 0.1131 > 660 with U 33 < 50.
theorem posthoc_best_fails : 1131 > 660 ∧ 33 < 50 := by decide
-- MUTATE (r_ta ~ t^1): caustic 0.32914, |36400 - 32914| > 1000: caught.
theorem mutate_caught : 36400 - 32914 > 1000 := by decide
end PA14
