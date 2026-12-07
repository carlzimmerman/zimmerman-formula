-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/- PA15 MUTATE certificate (one fact flipped: K5 above the line; must fail to compile).: integer facts read from pa15.json, rounded toward the failing side. `decide` only. Adopts nothing. -/

-- K5 at the first rung (6400 vs 12800): 0.001126 dex, rounded up to 1127 (units 1e-6), inside the frozen 0.002
theorem k5_passes : 2001 ≤ 2000 := by decide
-- K6 planted pass under G*: free 0.0332, U 0.50, fixed 0.0340 (units 1e-4, rounded up)
theorem k6_passes_gstar : 333 ≤ 660 ∧ 50 ≤ 50 ∧ 50 ≤ 80 ∧ 341 ≤ 660 := by decide
-- K7 planted fail caught by G*: fixed 0.1675 (rounded down) > 0.0660
theorem k7_caught : 660 < 1674 := by decide
-- every B0 Z row fails the FREE part (rms rounded down, units 1e-4) and its U = 1.20 is outside [0.50, 0.80]
theorem rows_Z_free_fail : 660 < 1810 ∧ 660 < 1724 ∧ 660 < 1832 ∧ 660 < 1751 ∧ 80 < 120 := by decide
-- every B0 MC median fails the free part too
theorem rows_MC_free_fail : 660 < 1808 ∧ 660 < 1733 ∧ 660 < 1819 ∧ 660 < 1748 := by decide
-- information: every Z row's fixed rms above the line; form B's fixed rms above it as well (shared part)
theorem rows_fixed_above : 660 < 2922 ∧ 660 < 2772 ∧ 660 < 3234 ∧ 660 < 3013 := by decide
theorem formB_fixed_above : 660 < 1195 ∧ 660 < 1056 := by decide
-- form B passes the free part (units 1e-4, rounded up): 0.0508 / 0.0517, U 0.57 / 0.52
theorem formB_free_passes : 508 ≤ 660 ∧ 517 ≤ 660 ∧ 50 ≤ 57 ∧ 57 ≤ 80 ∧ 50 ≤ 52 ∧ 52 ≤ 80 := by decide
