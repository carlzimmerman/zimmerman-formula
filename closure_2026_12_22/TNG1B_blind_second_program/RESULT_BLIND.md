# TNG1B: the blind second program of lane TNG1

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical / alt, never pooled. Written from `FROZEN_CRITERIA.md` of TNG1 alone. I did not open any program or output of the first program.

## 1. Open choices, written after checks (a) to (c) and before the reading

1. **Error of a bin.** Only the gas simulation's own error enters the chi-square, as in LHL1 (27 rooms left out, never below the count error). A line beside puts UM's own bin errors in too.
2. **Cap on the centre's stars.** Half of M200 times the median share that UM's halos hold inside 0.3 r200c (0.32 to 0.36). The centre's stars are those inside twice its half-star radius; in row 7 all its stars.
3. **Row 5.** "The halo's own speed" is sqrt(G M200/R200) on both sides.
4. **Stripped galaxies (t_d).** "As many as UM has" is a share, not a number per volume: in each bin and host class the same share as UM's lost ones have there, counted with the main q. "Compared with a centre of equal star mass": dark mass of the galaxy over the median of centres in the same step of 0.1 dex of star mass. The fit runs over the four bins at once with TNG's errors and no common factor. The t of each bin alone is printed.
5. **Row 4.** Wanted number per bin: (UM's others + q x lost) per centre above 10.6, times TNG's number of such centres. What is lacking is put back at the mean squared speed of the stripped ones of that bin.
6. **Row 8.** UM's satellites are weighted so that log M200 of their hosts, in steps of 0.2, is spread as in TNG's class, over all four bins of radius together.
7. **Row 10.** UM stays at its one snapshot (z = 0.19). TNG at z = 0 has its own radii and its own expansion.
8. **t is allowed from -0.5 to 2, as LHL1.** If a fit ends at an edge it is said, and the value on a wider grid is printed.
9. **Error of t.** As the page says. The scatter of planted rooms is only printed.
10. **Check (d).** TNG over UM at the best t, in the outer bin, without the common factor, as LHL1. If it fails, both words are CANNOT TELL.
11. **The mark.** I compare class F with -0.11 +- 0.31, and class P with both 0.49 (upper error 0.28) and the blind 0.19 (upper error 0.28). Any one of them more than two joint errors below TNG sets the mark. The page does not say whether the blind value alone may do so; I say which one does.
12. **Lines for (a).** The page gives none. Mine: 0.05 with LHL1's shape (M2500), 0.15 with this lane's shape (M500).
13. **Row 11** uses t = 1.56 with the main q. **Row 12** is LHL1's sum, 5.87 / 6.07 plus the change of the raw score, at the main t.
14. t - error, t and t + error are scored with the main q.

## 2. The words

**A: CANNOT TELL [THE REAL SKY IS SLOWER].** t of class P is 0.86 +- 0.12, but check (d) fails: in the outer bin TNG's galaxies move at 0.82 of UM's speed. The line is 7 per cent. Without that check the word would be FAST (n0 7.1, n1 -1.2).

**B: CANNOT TELL on both footings, for the same reason, with the same mark.** Without check (d) it would be:
- canonical: SETTLED, NOT CLOSED, ONE NAMED WINDOW. No voting row has another line.
- alt: STILL OPEN. W1 is 2.99 at t, 3.05 at t - error, 2.93 at t + error; the line is 3.

At the real sky's own values (t -0.11 / 0.19 / 0.49): canonical CLOSED AS FAR AS THE DATA GO / one window / one window; alt CLOSED AS FAR AS THE DATA GO at all three.

**The mark** is set by the blind value of LHL2 alone (2.2 joint errors). Class F against DESI's faint companions gives 1.97, just under the line. LHL2's main value gives 1.2.

**Why (d) fails (found after the reading, no vote).** TNG and EAGLE give a central galaxy the mean velocity of its whole halo. UM and Simba give it its own velocity. (This is what I know of the catalogues, not looked up here; the test below agrees with it.) In UM and Simba the centres move at about 0.2 to 0.3 of V200 against their satellites' mean; in TNG at none. If the satellites are read against the mean of the others in their halo, no centre is needed, and the outer bin gives 0.94 (P), 0.98 (A), 0.98 (F): inside 7 per cent. So the check caught a difference of definition, not mainly a difference in how satellites move. Units were checked: the density inside r200c and the speeds in the box are right.

## 3. Checks

| check | outcome |
|---|---|
| (a) Simba | P 1.56, A 0.65 with LHL1's shape; 1.53, 0.61 with M200 and M500: PASS |
| (b) planted 0.6 | P 0.610, A 0.593: PASS. Half of UM read against the other half: P 0.58, scatter 0.075 |
| (c) sabotage, planted 1 | P -0.46, A -0.50: PASS |
| (d) outer bin, TNG over UM | P 0.824, A 0.903, F 0.915: **FAIL in all three** |
| (e) class A, TNG100 against TNG300 | 0.35 +- 0.22 against 0.61 +- 0.06, 1.1 joint errors: PASS, no mark |
| (f) EAGLE class A | 0.54 +- 0.19 |
| scoring | LHL1's sky as it is: W1 3.46 / 4.11, W2 5.87 / 6.06: as on record |

## 4. t

| | class P | class A | class F |
|---|---|---|---|
| TNG300 z 0.2 | **0.86 +- 0.12** | 0.61 +- 0.06 | 0.52 +- 0.08 |
| TNG300 z 0 | 1.26 +- 0.15 | 0.70 +- 0.05 | 0.59 +- 0.08 |
| TNG300 z 0.3 | 0.52 +- 0.13 | 0.50 +- 0.06 | 0.38 +- 0.08 |
| TNG100 z 0.2 | -0.28 +- 0.50 | 0.35 +- 0.22 | 0.36 +- 0.27 |
| TNG100 z 0 | 0.82 +- 0.29 | 0.44 +- 0.16 | 0.00 +- 0.28 |

**t_d (class P) 0.46 +- 0.05**, chi-square 1.2; the bins alone 0.46, 0.46, 0.43, 0.75. Beside: class A 0.31, class F 0.29 (bad fits, chi-square above 100).

| s by bin | 0.08 to 0.20 | to 0.35 | to 0.60 | to 1 |
|---|---|---|---|---|
| TNG300, P (592, 911, 1450, 1666) | 0.666 | 0.556 | 0.517 | 0.530 |
| its error | 0.011 | 0.010 | 0.006 | 0.006 |
| UM, P, t 0 | 0.679 | 0.650 | 0.614 | 0.639 |
| UM, P, t 1 | 0.807 | 0.724 | 0.636 | 0.644 |
| UM, P, best t (common factor 0.823 comes on top) | 0.786 | 0.712 | 0.632 | 0.643 |
| TNG300, P: stripped | 0.571 | 0.435 | 0.366 | 0.371 |
| TNG300, P: the others | 0.719 | 0.603 | 0.540 | 0.542 |
| UM, P: lost | 0.447 | 0.392 | 0.358 | 0.377 |
| UM, P: the others | 0.791 | 0.740 | 0.652 | 0.657 |
| TNG300, A | 0.783 | 0.654 | 0.595 | 0.567 |
| UM, A, t 0 | 0.760 | 0.694 | 0.644 | 0.623 |

The fit of class P is bad: chi-square 26.5 for 3, and the common factor sits four times its allowed 5 per cent away from 1.

## 5. Word B, every voting row (canonical / alt)

"open" = NOT CLOSED, ONE NAMED WINDOW; "closed" = CLOSED AS FAR AS THE DATA GO.

| row | t | W1 | W2 | line |
|---|---|---|---|---|
| main | 0.86 | 2.20 / 2.99 | 5.39 / 5.60 | open / open |
| t - error | 0.74 | 2.27 / 3.05 | 5.39 / 5.58 | open / **closed** |
| t + error | 0.98 | 2.12 / 2.93 | 5.38 / 5.60 | open / open |
| 1 all lost kept | 0.95 | 2.51 / 3.20 | 5.71 / 6.02 | open / **closed** |
| 2 half of the number | 0.93 | 1.76 / 2.68 | 5.17 / 5.35 | open / open |
| 3 t_d | 0.46 | 2.44 / 3.19 | 5.37 / 5.51 | open / **closed** |
| 4 missing put back | 0.81 | 2.23 / 3.01 | 5.39 / 5.59 | open / **closed** |
| 5 over the halo's own speed | 0.46 | 2.44 / 3.19 | 5.37 / 5.51 | open / **closed** |
| 6 without the nearest bin | 0.23 | 2.64 / 3.35 | 5.38 / 5.52 | open / **closed** |
| 7 total star mass | 0.66 | 2.31 / 3.09 | 5.38 / 5.56 | open / **closed** |
| 8 hosts weighted | 1.01 | 2.10 / 2.91 | 5.38 / 5.59 | open / open |
| 9 factor free to 15 per cent | 0.90 | 2.17 / 2.97 | 5.39 / 5.60 | open / open |
| 10 z = 0 | 1.26 | 1.90 / 2.76 | 5.28 / 5.47 | open / open |
| 11 Simba | 1.56 | 1.60 / 2.57 | 5.12 / 5.27 | open / open |
| 12 W2 the indirect way | 0.86 | 2.20 / 2.99 | 4.84 / 5.00 | open / open |

W1 below 3 is OPEN AGAIN, else ONLY STRAINED here. W2 is FLOOR STANDS in every row but row 12 on canonical, FLOOR LOWERED.

## 6. What is weak

1. **t is read against a centre that is not a galaxy's.** Section 2 says why. It moves t, not only check (d). In hosts with at least 4 other satellites, class P gives 0.45 +- 0.25 without the centre (chi-square 2.8) and 0.75 +- 0.23 for the same galaxies against it (12.8). Class A: 0.20 against 0.40. Giving TNG's centres UM's motion (0.2 to 0.3 of V200) moves t to 0.80 to 0.75 and t_d up to 0.58 to 0.67. My guess is 0.4 to 0.8. There canonical stays open and alt lies on the line or above it.
2. **The error 0.12 is too small.** The same box gives 0.52, 0.86 and 1.26 at z 0.3, 0.2 and 0. The fit is bad (chance 1e-5), and leaving out the nearest bin gives 0.23. An error near 0.3 is honest.
3. **"SETTLED" would look firmer than it is.** Line 1 hangs on one number, W1 below 3, which carries a noise of 0.1 to 0.3 from the directions of view. On canonical it would be settled for simulations only: at the speed of DESI's faint companions W1 is 3.04 and the line is the other one. The mark must stand next to the word.
4. **The rows are not independent.** All but Simba's use the same TNG box and all use the same UM sky, the same weight of lone pairs and the same light score. Fifteen equal lines are not fifteen confirmations.
5. **The mark hangs on a hair.** 1.97 does not set it, 2.2 does. The page does not say whether the blind value may set it alone.
6. **Stripped galaxies are picked by a mass that depends on place.** The halo finder of TNG gives a galaxy near a centre too little dark mass, most at its closest point, where it is fastest. That can push t_d up. That the most stripped ones are the match of UM's lost ones is assumed, not shown.
7. **Checks (b) and (c) are easy.** In (b) the same galaxies stand on both sides; my reading of one half against the other is harder and also passes. In (c) any flat profile gives an answer far from 1.
8. **The page does not say if check (d) is read before or after the common factor.** I read it before, as LHL1 did. After it, (d) could never fail.
9. After the reading I added one column (the velocities) to the table in `tng1b_core.py` for section 2. The reading was run again and is the same to the letter.

Files: `tng1b_core.py`, `tng1b_checks.py/.out` (before), `tng1b_real.py/.out` (the reading), `tng1b_score.py`, `tng1b_floor.py`, `tng1b_words.py/.out`, `tng1b_why.py/.out` (after the fact, no vote).

Termination line: TNG1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
