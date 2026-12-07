-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/- PA12 MUTATED copy (t6: the sigma x 10 twin claimed to bite); must fail. PA12 certificate: integer facts from pa12_A.out / pa12_A.json (rms in units of 1e-6, rounded toward the failing side where it
   matters; counts exact). Checked by `decide`. Adopts nothing. -/
-- S1: fast vs exhaustive solver agree 160 of 160 (rule >= 159); MUTATE twin 7 of 160
theorem s1 : 159 ≤ 160 ∧ 7 < 159 := by decide
-- S2: worst independent-ODE residual 0.0065 <= 0.0100 (units 1e-4)
theorem s2 : 65 ≤ 100 := by decide
-- T2: DS2 rows pass (worst DS2|B-DM|AC, 9 of 8099 unsolved); DS1 rows fail (best DS1|B-Du|none, 445 of 8099 unsolved)
theorem t2_ds2 : 99 * 8099 ≤ 100 * (8099 - 9) := by decide
theorem t2_ds1 : 100 * (8099 - 445) < 99 * 8099 := by decide
-- T3: |deconvolved - injected| <= 0.030 at 0.10, 0.20, 0.30 (0.118307 vs 0.106948; 0.191898 vs 0.193442; 0.277480 vs 0.279674)
theorem t3 : 118307 ≤ 106948 + 30000 ∧ 193442 ≤ 191898 + 30000 ∧ 279674 ≤ 277480 + 30000 := by decide
-- T4: planted pass under G*: free 0.019062 <= 0.066, U 0.50 in window, fixed 0.019399 <= 0.066
theorem t4 : 19062 ≤ 66000 ∧ 50 ≤ 50 ∧ 50 ≤ 80 ∧ 19399 ≤ 66000 := by decide
-- T5: planted fail: free part passes (0.051641, U 0.70) but the fixed-Upsilon part fails (0.116697 > 0.066), so G* FAILS
theorem t5 : 51641 ≤ 66000 ∧ 66000 < 116697 := by decide
-- T6: sigma x 10 moves rms by under 5 % (0.098626 vs base 0.096783: 100 * 98626 < 105 * 96783); c and abundance twins bite
theorem t6_sigma_no_bite : 105 * 96783 ≤ 100 * 98626 := by decide
theorem t6_others_bite : 105 * 96784 ≤ 100 * 148765 ∧ 105 * 96784 ≤ 100 * 133101 := by decide
-- information: form B fails the fixed-Upsilon part of G* on half A (canonical 0.119508, alt 0.105612)
theorem formB_fixed : 66000 < 119508 ∧ 66000 < 105612 := by decide
