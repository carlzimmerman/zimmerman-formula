# FLP1 departures from FROZEN_CRITERIA (4bf4abdf33) and ADDENDUM_A1 (2b4e635881)

1. **KA4.** The first run compared the interpolated ratio M_dyn / M_b with RB1's loader and missed by 1.9e-3. RB1 interpolates the two masses, not their ratio. The check now does the same and
   gives 0. No graded number changed (`main` and the flip intervals are identical before and after).
2. **KA5.** The published temperature files give radius in R500 and temperature in T500, not kpc and keV. The first run read them wrongly and found one cluster. T500 now comes from the same points
   in keV in the companion file. KA5 passes with 5 / 4 clusters. Its own cluster slope (-0.39 / -0.36) would turn Part 1's NO VERDICT into DIFFERENT SHAPE; it is a check, not the headline.
3. **Post hoc lines, marked as such, set no word:** the slope in radius, X at the law's own radius, a gradual rise instead of a step, and the excess in bins of law speed.
4. **KA7.** As frozen it quoted RNP1's 319 to 598 kpc, which covers both footings. On canonical IC1633 lies above v*, so RNP1 stores no R_3 for it and the range ends at 560: FAIL as frozen on
   canonical, PASS on alt. The per-footing range RNP1 prints (R500 / R_3) is reproduced on both.
5. **Part 3's flip speed with the groups at R500** is superseded by Addendum A1, written after that number was seen.
