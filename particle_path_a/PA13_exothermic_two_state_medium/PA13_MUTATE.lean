-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/- PA13 MUTATE (K5 flipped to a pass; must fail): integer facts from pa13.json (run via D1 + D2), scaled and rounded toward the failing side
   where it matters; plus the kick arithmetic of RECORD_CHECK.md. `decide` only. Adopts nothing. -/

-- K5 (grid 3200 vs 6400): 0.002141 dex in units of 1e-6 dex is above the frozen 0.002 -> K5 misses
theorem k5_misses : (2141 ≤ 2000) := by decide
-- K7 planted fail still passes the gate: rms 0.05672 <= 0.0660 and 0.50 <= U 0.62 <= 0.80 (units 1e-5, 1e-2)
theorem k7_not_caught : 5672 ≤ 6600 ∧ 50 ≤ 62 ∧ 62 ≤ 80 := by decide
-- K6 planted pass passes: rms 0.03317 <= 0.0660, U 0.50
theorem k6_passes : 3317 ≤ 6600 ∧ 50 ≤ 50 ∧ 50 ≤ 80 := by decide
-- information: every zero-scatter row and every MC median above the line 0.0660 (units 1e-4, rounded down)
theorem rows_above_line :
    6600 < 18108 ∧ 6600 < 17246 ∧ 6600 < 18334 ∧ 6600 < 17515 ∧
    6600 < 18093 ∧ 6600 < 17341 ∧ 6600 < 18198 ∧ 6600 < 17494 := by decide
-- information: U_median 1.20 sits above the gate's 0.80 ceiling (units 1e-2)
theorem u_above_ceiling : 80 < 120 := by decide
-- twins: v_kick 50 and sigma x 0 move rms by 38.4 % (>= 5 %); w -> infinity by 0.69 % (< 5 %) (units 1e-4)
theorem twins : 500 ≤ 3844 ∧ 69 < 500 := by decide
-- kick at the paper's benchmark (Delta m 100 eV, m 40 GeV, c 299792 km/s): v^2 m = 2 c^2 Delta m -> 21 < v < 22 km/s
theorem paper_kick : 21 ^ 2 * 40000000000 < 2 * 299792 ^ 2 * 100 ∧ 2 * 299792 ^ 2 * 100 < 22 ^ 2 * 40000000000 := by decide
-- splitting needed for 450 km/s at 40 GeV lies between 45 and 46 keV
theorem bench_split : 2 * 299792 ^ 2 * 45000 < 450 ^ 2 * 40000000000 ∧ 450 ^ 2 * 40000000000 < 2 * 299792 ^ 2 * 46000 := by decide
