# REVIEW of HFL2 (RESULT.md, DEPARTURES.md)

**SOUND WITH FIXES.** All table entries and words match `hfl2_predict.out`. The headline is too kind, and the reason given in plain words is not what makes most of the effect. The blind folder was not opened.

## To fix, most serious first

1. **Headline: "Flat enough, yes".** The headline law is too flat at the middle by 6.2 / 7.8 errors, and WITHIN THE BRACKETS sounds better than it is. On alt the whole range (0.147 to 0.458) lies above 0.146. For log M* 10.5 to 11 it lies above the data on both footings
   (from 0.129 / 0.141, measured 0.110), for 11 to 11.5 on alt (from 0.171, measured 0.163). There the word comes only from the rule's "else".
   Better: "Too flat at the middle of the inputs: 0.236 / 0.259 against 0.146 +- 0.015, by 6.2 / 7.8 errors. The inputs are so loose (a factor of about 1.8 either way) that the frozen word is WITHIN THE BRACKETS, which decides nothing."
2. **The plain-words reason describes the far limit, not the measured range.** The argument itself is right: first order for sharp balls, second order for soft windows and field equations. But S-gauss has no first-order trace and is still 2.7 times flatter than the present field (P: 3.4),
   while its far coefficient (16/3 against 4.5) is worth only 1.2. In the test galaxy P and S-gauss give 0.180 and 0.176 at 3 r_M, 0.143 and 0.131 at 6 r_M (field 0.106, 0.059). So most of the gain is shared by soft windows and is not the sharp edge.
   Nor does P fade as 1/distance here: from 45 to 230 kpc/h its local f falls as distance^-0.6, the present field's as distance^-1.1 and not ^-2 (`hfl2_radius.out`).
   Better: "Far out, sharp balls keep a trace that fades as size over distance and the present field's fades nearly as the square. At the measured distances neither limit is reached, and soft windows give most of the same extra flattening."
3. **"About 3.4 times flatter than the present field gives"** is right for P, all red, middle inputs (3.40 / 3.43). Say so. By column it is 4.9, 3.8, 3.0; for S-gauss 2.7, for S-poisson 1.7.
4. **"S-gauss is the version with a sound relativistic home."** BLW5's word is HEALTHY AT A PRICE, is UNREVIEWED, and holds only with a cut at 24 parsecs; uncut it FAILS AT R7. S-gauss here is uncut. That the two windows are the same is right (both Gaussian, same point-mass condition, 2.9 parts in 10,000 at most).
   The reader is also not told that this lane's headline member, uncut sharp balls, FAILS in BLW5.
   Better: "S-gauss has the window that BLW5 (unreviewed) calls HEALTHY AT A PRICE once it is cut at 24 pc; P, uncut, fails there."
5. **"The amount of stretch does not need an unseen stretched halo if the law acts on windows."** The law makes only 0.56 to 0.71 (alt 0.62 to 0.78) of the round signal, so more mass is still needed. At the middle inputs under P it would have to lie ACROSS the galaxy (-0.30 +- 0.05, alt -0.43 +- 0.06).
   That is a difficulty for P at those inputs and belongs beside this sentence.
6. **"With one free factor for each law chi^2 is 8 to 12"** holds for the four laws named. Left out: ROUND 19.3, T(5.55) 12.1 / 12.9, T(178) 25.9 / 27.9. On alt the factor P wants (0.55) is just outside what the brackets allow (0.57 to 1.77).
   "No law makes the dip in the middle column": the dip is weak. One constant fits the three columns with chi^2 5.3 for two degrees of freedom, better than every law here, and the paper reports no trend with mass.
7. **Certified.** "The extra density's l = 2 part is (9/4) J2 / r", "A soft window has no first-order term" and "(16/3) q/r^2" are not derived from the window law in Lean. The theorems check integrals, Laplacians and arithmetic with the weights put in by hand;
   `L3_no_first_order` only says that a sum with zero first moment stays zero when multiplied by a slope. K3 and K5 test the coefficients numerically. "Always leave a first-order trace": proved is J > 0 (extra round mass); a stretch also needs J2 not zero.
   Better: "Certified: the inequality, and the algebra steps behind 9/4, 3/2 and 16/3. The set-up is by hand; the solver confirms the coefficients."
8. **Checks: "for all three windows".** The hand formula was tested for balls (0.7 per cent) and S-gauss, not for S-poisson. T(5.55) and T(178) have no known-answer test in these outputs. State here, not only in DEPARTURES.md, that K2 FAILED as first frozen (8.0, 5.6, 2.8 per cent high).
9. **FALLS LIKE THE LAW** only compares with a constant shape. P is better than that by 7.9, the present field by 3.9 (HFL1, NOT SETTLED), so it does not single out windows; and the heights it wants are 1.03, 0.46, 0.61 of the prediction. Add one clause.
10. **"It pulls against the Milky Way."** Nothing in this lane computes it. `../BLW_window_law/BLW1_discs/mw.out` does: at 1.1 kpc 85 to 115 / 91 to 122 Msun/pc^2 for P, above the present field (71 to 92 / 75 to 97) in every row. Cite that as unfinished work, and say that it is about 1 kpc from a disc, not 100 kpc from a red galaxy.
11. **Outer light.** arXiv:1404.2123 says the inner component is always more elliptical than the outer, and that the outer one gets flatter with mass. For heavy galaxies that disagrees with arXiv:1102.4330 (0.25 to 0.30). Give both: a rounder outside would bring P down towards the data.
12. **"The galaxy is alone."** Add that HFL1's neighbours (about +0.02, no word there) would probably push P further over.
13. T(178) is ON THE NUMBER in the two heavier columns on both footings; say it beside its SHORT. By the frozen rule ON THE NUMBER counts only after the blind repeat: say so above the tables. The line BLIND_SECTION must be filled or removed.

## Checked and found right

- Both tables, every entry, gap and word, the edge cases included (+2.0 is "within"); the radius numbers and ratios; f of the rest (0.07, -0.13, -0.30; alt 0.05, -0.20, -0.43); the shape words.
- The inequality and its equality cases; 9/4 J2 against the solver; 5.333 for S-gauss; both mutations fail for all three windows; the twin fails 5 of 5; standard axioms where printed.
- BLW4: LENSES FAIL, 0.69 of the lone pull at 200 kpc. The two commits named exist, in that order.
- No home paths, addresses, personal names or pooling; kappa is called fitted. Not checked: the solvers line by line.
