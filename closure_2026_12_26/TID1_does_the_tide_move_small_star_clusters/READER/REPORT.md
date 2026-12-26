*The independent reader's report on the draft of the result page, 26 December 2026, as delivered. What was changed after it is on the [result page](../RESULT.md).*

**The stream stands: my own code finds it and nothing I tried removes it. "Needs no new pull" (part 2) does not stand as written. Change points 1 to 4 before it goes out; the @@ cells still wait for the second program.**

## Findings, worst first
1. **"NOTHING LEFT" cannot see what it is said to exclude.** Your made-up sky with 0.15 km/s of something else added (`tid1_read_fake_more_1`) reads B = +0.193, e = 0.107 in the not-read-before set: also NOTHING LEFT by rule 3 (1.8 e; alt too). The other set gives CANNOT TELL. 0.15 km/s is the whole old gap: sqrt(0.247^2 - 0.201^2) = 0.144. The word follows the rules but only means "can be accounted for". Clean Newton skies read about +0.06, not 0.

2. **Evidence against that headline is left out** (AFTER/).
   - `after_steady`: with tide and doubles in, the real sky still wants a steady 0.12 km/s and masses x 0.63, +41 in log likelihood; Newton skies give +15 to +26.
   - `after_masses`: with masses counted anew, the wrong pattern stays (steady speed +32).
   - "About half of it" is generous. Masses wrong by 1.6 move the slope 0.31 to 0.27 (read: 0.18) and the log likelihood -12 to -4 (read: +36): a sixth to a third.
   - A factor of 2 gives the slope, but only +16 to +19 of the +36, and too much scatter (0.10 to 0.11; real 0.086). It works only with the second error recipe.

3. **The two sets of clusters disagree, unsaid.** F = 0.41 +- 0.12 (493 not read by OCL1) against 1.00 +- 0.12 (171 read): 3.5 errors apart. Eight Newton skies give differences of -0.23 to +0.18. Small ones not read before (407; my run of your fit): 0.36 +- 0.14, below your 0.55 line. My slopes lean the same way: 4.2 +- 1.4 against 9.2 +- 1.9 km/s per kpc. "Not FRAGILE" holds by the letter, but "as Newton asks" leans on the near, well-known clusters.

4. **The tide gets too much credit.** `tid1_check.out`: clusters computed star by star WITHOUT a tide are already 1.29, 1.17, 1.16 times the plain formula; with it 1.32, 1.27, 1.38. So about 90, 60 and 40 per cent of the extra is not the tide. Say it in the Answer. Also, OCL3 read 0.27, this page 0.247: that part of the closing is unexplained.

5. **Strength quoted with the small error.** 0.75 +- 0.09 in the Answer; the total is 0.32. It lies below all eight clean Newton skies (0.81 to 0.99).

6. **"No made-up stream used" is true, but the made-up stretch is,** and it lifts the strength. My slopes: P = 6.2 +- 1.1, axis +3 +- 4 without stretch; 6.0 +- 1.1, +11 +- 4 with my own stretch; 7.8 +- 1.2, +5 +- 3 with yours. Your slopes without stretch: 6.7 +- 1.0. Say 6 to 8, axis 3 to 11 degrees.

7. **Direction.** Within 2 kpc, cos 2f and cos 2l are 97 per cent the same. The data show an axis parallel to the Sun-centre line, not that it turns toward the centre from place to place (both terms in: P = 4 +- 5).

8. **MOND with an outside pull,** my run at 1.45 times: F = 0.99 +- 0.12, H = 0.78. Misfit 17 below Newton's (bootstrap 16 +- 14, about 1 error), while all eight Newton skies prefer Newton. No evidence, but print it.

9. **Smaller.** 523 clusters in the rules, 518 read: say why. "No overall error of their masses": the table has e_MassJ, middle 14 per cent; say "only a formal error". "Factors of 5 and more" has no source in the lane. The law's smooth round pull is missing from the weak points.

## Wording I would accept
- "just where Newton says" -> "in the direction Newton says" (the doors were not located).
- "needs no new pull" -> "The middle speed can be accounted for without a new pull; its change with mass cannot yet, and 0.15 km/s of something else could have gone unnoticed."
- "does not hold inside star clusters" and "no law of every weak pull" -> add "unless the Galaxy's outside pull counts" (about 2.3 a0 there).
- "still Newton's" -> "within about a factor of 2 of Newton's".
- Title and figure: drop "small" (141 of 664 have over 250 stars); label the law "no outside pull".

**Too hard on itself:** the direction was fixed beforehand and shows without any made-up cluster. Say that first.

## What did NOT break it
- Own code, 664 clusters: slopes agree (correlation 0.92), P 5.5 errors above 0.
- Field stars in the Galaxy's shear would give about -30 sin 2l; Q is +1 to +2.5, so few such strays.
- Left-over Sun motion, line-of-sight speed, distance scale: P 5.5, still 4 to 5 errors. Speed errors under 0.5 km/s: 8.5 +- 1.3. Without the 100 weightiest: 5.2 +- 1.4.
- Ecliptic latitude (Gaia's scanning): 6.5 +- 3.3, not decided. Dust and member picking: not tested.
- The law's side is fair: births at 1.5 times balance, missing from its library, give no stream either.
- Sums hold: doors 8.6 and 32.7 pc; a0 over the pull 201 / 242. The total errors I re-added and the numbers I checked match the outputs.
