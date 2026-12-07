-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/- PA13 D3 MUTATE (K5 flipped to a pass; must fail) (PA12's joint gate G*): integer facts from pa13.json (run via D1 + D2 + D3), rounded toward the
   failing side where it matters. `decide` only. Adopts nothing. -/

-- K5 unchanged by G*: 0.002141 dex (units 1e-6) above the frozen 0.002 -> the SPARC word stays NOT EVALUABLE
theorem k5_still_misses : (2141 ≤ 2000) := by decide
-- K7 now caught: planted fail fixed-Upsilon rms 0.1675 > 0.0660 (units 1e-4, rounded down), so it FAILS G*
theorem k7_caught : 660 < 1674 := by decide
-- K6 still passes G*: free 0.0332, U 0.50, fixed 0.0340 (units 1e-4, rounded up)
theorem k6_passes_gstar : 333 ≤ 660 ∧ 50 ≤ 50 ∧ 50 ≤ 80 ∧ 341 ≤ 660 := by decide
-- information: fixed-Upsilon rms of every B0 zero-scatter row above the line (units 1e-4, rounded down)
theorem rows_fixed_above : 660 < 2922 ∧ 660 < 2772 ∧ 660 < 3234 ∧ 660 < 3013 := by decide
-- information: form B fails G* by its fixed-Upsilon part on both footings (0.1195 canonical, 0.1056 alt; units 1e-4)
theorem formB_fails_gstar : 660 < 1194 ∧ 660 < 1055 := by decide
