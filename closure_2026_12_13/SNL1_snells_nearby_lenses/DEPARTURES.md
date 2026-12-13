# SNL1 departures and readings of the frozen criteria

Nothing in FROZEN_CRITERIA.md or snl1_inputs.csv was edited. Where a line needed a reading, the reading is below.

1. **K0a fails on one variant row.** V1_S15:SNL-2 gives Sigma_cr pi R_E^2 = 13.03e10 Msun against the tabulated
   11.5e10 (ratio 1.133; the 5% line fails). Its kpc radius (2.231) matches the published 2.23, so the geometry
   agrees and the tabulated mass does not (S15 state R_Ein was lowered 12% for a companion; the table's theta_E may
   be the unlowered one). What was done: the row is kept out of every mean that would use it (V1 and V6, so those
   two variants are means of 3 rows); its per-lens numbers and words are still printed. The criteria's word rule reads
   K0a/K0b per row ("fewer than 3 primary rows pass K0a-K0b"), so the global K0a flag in snl1.json (false) does not
   by itself make a word NOT EVALUABLE; all four primary rows pass.
2. **C18a rows and K0a.** SNL-1 and SNL-2 (primary) are "reported, not checked" as the criteria say; they are counted
   as passing K0a. Their ratios are 1.014 and 1.121 (the aperture is not the Einstein radius there).
3. **V6 rows.** "On the S15-based rows" is read as: SNL-0 (primary) and the two V1_S15 rows take S15's CvD12 J-band
   Upsilon_ref (1.27, 1.46, 1.40); J0403 is kept with its own reference. S15's CvD12 values carry no error in the
   input table; the fractional error 0.12/1.47 (the criteria's fill for a blank e_Yref) is used. With item 1, the V6
   mean is over SNL-0, SNL-1 (S15) and J0403.
4. **Mean in the twins.** "Mean alpha_B" in twin_a and twin_c is the inverse-variance weighted mean (the primary
   statistic of Section 2).
5. **twin_b rows.** "Every row" is read as all six rows of the input table (primary and V1_S15). The alpha_rep test
   (doubling within 1%) holds exactly by construction, since alpha_rep is linear in 1/Upsilon_ref.
6. **Error propagation.** The derivative with respect to L_ap and to Upsilon_ref is the same number (alpha_B depends
   on their product only); it is taken once by central difference in ln(Upsilon_ref x L_ap), step 1e-3, and applied
   to both relative errors in quadrature, as Section 2 asks.
7. **SLACS roots.** All 70 SLACS roots lie inside [0.05, 5] in every footing and variant; none was dropped.

None of these readings was chosen after seeing a word; items 1 and 7 are what the run found.
