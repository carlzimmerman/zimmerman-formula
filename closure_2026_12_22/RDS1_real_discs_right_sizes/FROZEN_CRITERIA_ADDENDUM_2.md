# RDS1 addendum A2: a sharper test, written before our own real fit was read

2026-12-22. The real word fits of this lane are running; none has been read. Read before this was written: the blind program's result (no bend; live A -0.047 +- 0.055 and -0.055 +- 0.051; share found 0.44 / 0.45), so this is **not blind**. The words of `FROZEN_CRITERIA.md` stay as they are and are printed first. This is a second test with its own words, not a repair of the first.

**Why.** The first test lowers the least allowed value by the share of a true bend that a plain fit still finds when the tables have errors. That throws information away: errors in the tables do not remove the bend from the sky, they only blur our forecast of it. Here the blur goes into the forecast of each disc, and what the method can tell is measured on made-up skies.

**Method** (`rds1_sharp.py`).
1. For each disc 120 forecasts are drawn: a draw of the depths, an error of the pull (from the 600 discs of `rds1_scatter.py`, one of similar pull), own mass 0.2 dex, size 0.1, halo mass 0.2, r_s 0.1. The likelihood of the disc is the mean over its 120 forecasts, with SYN14's noise and outliers (four widths by strength of the mean forecast).
2. Statistic: T(A) = 2 [ln L(0) - ln L(A)], noise refitted at each A. Large and positive: no bend preferred.
3. **Made-up skies, 60 of each kind:** the tables are the truth; the observer's tables carry all the errors above once more; the measured shapes with random signs are the noise; the true bend is A x the table's, A = 0, 0.55, 1.
4. z_A = (T_real - mean of T in skies with a true bend A) / their scatter; and the share of A = 0 skies with T below the real one, which must lie between 0.01 and 0.99, or the test is not usable.

**Words, per footing,** for the table's halo and for TTG1's theory (all five amounts, the kindest counts), for both live halos, h 0.2, slope 0.5, n 8; the kindest halo counts. With A = 0.55 as the least allowed value, as before:
**RULED OUT** z at least 5; **STRAINED** 3 to 5; **NO POWER** if the mean of T in A = 0 skies is less than 3 scatters above that in A = 0.55 skies; else **NOT DECIDED**. The scatter used is the larger of the plain one and half the 16 to 84 per cent range; as 60 skies cannot show a tail of 5 errors, "RULED OUT" also asks that no sky of 60 with A = 0.55 reaches the real T.
Attacks printed beside, no word: h 0.1 and 0.3; slope 1; errors of the tables 1.5 times larger; strongest 1 per cent of discs out; i band. **FRAGILE** if the word changes in the i band, with the strongest 1 per cent out or with errors 1.5 times larger.

The paper prints both tests. If they disagree, the milder word is the headline.

Expected: table's halo STRAINED 0.45, RULED OUT 0.25; TTG1 STRAINED 0.4, NO POWER 0.3.

Termination line: RDS1 addendum A2; information only; changes no gate word.
