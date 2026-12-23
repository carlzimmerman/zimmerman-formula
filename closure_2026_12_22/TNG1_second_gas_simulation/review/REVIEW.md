# TNG1: independent hostile review

2026-12-23. Reviewed: `RESULT.md` as on disk at 07:28 (not the first version). Own programs: `review_speeds`, `review_more`, `review_yard` (tables read directly; own matching, circular speeds and fit), `review_scores` (LHL1's scorer on purpose, own points and own error treatment). Information only; adopts nothing. Pairs of numbers are canonical / alt, never pooled.

**Verdict: SOUND WITH CHANGES.** The mend holds. No frozen word changes. Five sentences say more than the evidence.

## 1. Errors that change a number or a word

1. **"At any t from 0 up" (canonical) is false as written.** It holds only for the main number of lost galaxies. With all of them kept, the soft clock reads 3.50 at t = 0 (the lane's own `tng1_words.out`), 3.42 at 0.11 and 3.08 at 0.37: line 1 is then "closed". The direct reading t_d is also 0.37 when all are kept, so two voting rows taken together (1 and 3) close canonical. By the letter the rows are read one at a time and SETTLED stands.
2. **"One stiffness of 2 per Mpc stays excluded in every row" is false.** Frozen voting row (12), LHL1's indirect way, reads 4.72 / 4.86: FLOOR LOWERED. The row is missing from the table. Line 1 stays the same, but there the window has a second member.
3. **"Whatever the lost galaxies do" (TNG300's own pairs as the sky) is false.** How much the clock slows a pair still comes from UM's lost ones: 2.60 / 3.32, 2.30 / 3.09, 2.24 / 3.02 in the lane's own output. The page prints the middle one only.
4. **The error of t is still too small.** Class P chosen afresh at each output reads 0.64, 0.96, 1.12, 1.40 at outputs 78, 79, 84, 85 (z 0.30, 0.27, 0.20, 0.18). One box moves by 0.3 in 0.2 to 0.3 billion years. The lane's 1.13 from the first output alone is in `tng1_mend.out` and not on the page; the tagged satellites at the second output alone give 1.52. 0.25 to 0.3 is fair. With it the words stay.

## 2. Errors that change a sentence

5. **"'As fast as their neighbours' hangs on the mend."** Not so: before the mend t was 0.86 +- 0.12, which is also near 1, and halving the centre's own motion takes my 1.35 only to 1.17. It hangs on whether the centre is used at all.
6. **0.54 against 1.32 compares different galaxies.** In the same groups it is 0.54 against 0.97 (output 84), or 0.62 against 1.15 (both outputs). The page now half says so. Simba read the same way gives 1.20 +- 0.42 (`tng1b_free_real.out`); that belongs beside it.
7. **"Faster than the recipe is well supported"**: "supported". The reading without a centre is 0.11 +- 0.24 at z = 0.3; t_d fits badly (chi-square 15.5 for 3) and its 0.05 is the floor set by the page.
8. **"Ground (c) is met on canonical"** is too strong. The addendum asks that the lost galaxies "prove fast". LHL1's word is CANNOT TELL, this word is after a mend, one reading of three is 0.11 to 0.71, and the real sky at -0.11 closes the line. A fault in the simulated sky is also not a matter of footing. Better: "would be met if the simulations are believed; it changes KWH1's word, not KTP1's".
9. **The title and the mark hang on the same choice.** DESI's 0.49 is not below 0.54 or 0.37. With an error of 0.25 the distances are 2.2 and 3.0, not 2.8 and 3.8.
10. **Table of pairs:** DESI is as slow in the farthest ring (12 +- 6 per cent) as in the nearest (13 +- 6), and there only about 3 per cent of the pairs hold a lost galaxy (LHL1). The page names the nearest ring only. Both are about 2 errors.
11. **The Bullet.** True for 5 per Mpc, but CXC4's word for the whole window is CANNOT TELL, FRAGILE (stiffer settings get through), and that must stand there. In the other direction the page undersells: in the skies I scored the soft clock is below 3 only at 5 per Mpc, and at 3.5 where t is high (2.91 / 3.04 at t = 1.32). From 6.3 on it reads 3.1 or more even with no lost galaxy at all. So the stiffnesses that light and pairs leave open are the ones CXC4 shuts in every pass tried. Nothing between 5 and 6.3 was scored.
12. **"The same numbers to the last digit"** holds for the main class of the first reading. Rows differ: over the halo's own speed 0.38 against 0.46, hosts weighted 1.17 against 1.01.
13. **"The outer bin agrees (0.96)"**: inside the line of 7 per cent, but 3.8 of its own errors from 1.
14. **"Centres that jump do not carry the result (without them 1.30)"** quotes the mildest cut. Leaving out centres above 0.7 and 0.5 V200 gives 1.19 and 1.04 (those cuts also remove real motion).
15. **"Mostly in the centres."** Part of it is the yardstick: UM's lost galaxies are tied to the centre, so a mean that contains them hides its motion. Against satellites that kept their halo, TNG300's centres are 1.5, 1.4, 1.2 and 1.2 times as fast as UM's by bin. Counting each group once there is hardly a difference above log mass 13.2 (0.261 against 0.238; 0.207 against 0.221). The sentence survives, softer.

## 3. tng1_direct_sky.py

- **Putting TNG300's ring speeds in for UM's is right.** The ratio is taken from one set of views (2 to 3 per cent off the mean over views). I put TNG300's speeds into every view directly: 2.31 / 3.09 for the lane's 2.30 / 3.09.
- **The error treatment holds roughly.** The 200 draws show how the score wobbles; TNG300's error is not in the score. Put in, it gives 2.23 / 3.03. My 60 draws: below 3 in 98 and 37 of 100 (lane 95 and 36).
- **What is missing: the weight of the halos.** 0.8821 is the real halos' weight over UM's, not over TNG300's. At equal rank in stars TNG300's centres have 1.04 to 1.11 times UM's median mass, 0.81 to 0.87 times its mean (log stars 10.3 to 11.3). A change of 10 per cent moves the score by about 0.5: 1.75 / 2.43 at 0.9, 2.74 / 3.43 at 1.1. So "alt sits on the line" is known to about +- 0.6 only. Which mean counts for the weight I did not settle.

## 4. Rules

- Words, mark, SETTLED and HANGS follow the page and its amendments; the programs apply them as written; the blind program agrees. Row 12 was counted but not shown.
- By the frozen page alone the word is CANNOT TELL. The page says so and carries the mark.
- Not said: when A2 was committed (07:15) the centres' motion of class P by bin was already printed (`tng1_mend_checks_first.out`), which nearly gives the mended speed. "Before any mended speed" is right by the letter.
- Everything made after the reading is named in D11 to D14.

## 5. Tried and not broken

- **Units.** Satellites' core way against the listed velocity: slope 1.008 in each direction; density inside r200c 0.9998 of what it must be.
- **The mended speed is motion, not noise.** Centres without a companion differ from their listed velocity by 0.03 to 0.04 V200 (rms 0.05), hosts of class P by 0.17 to 0.24. Satellites far out scatter by 5 km/s (rms 14).
- **Noise does not raise t.** 40 km/s or 0.15 V200 added to every centre moves t by -0.02: it lifts all bins alike.
- **Own program:** t = 1.35. The change of the separation alone, without any listed velocity: 1.33. Only satellites with fewer stars than their centre, on both sides: 1.27 (TNG300 has 2 to 7 per cent of the other kind, UM 17 to 19).
- **Fair to UM?** A core against a core; Simba's galaxies move like TNG300's cores (0.32 and 0.20 against 0.26 and 0.21 of V200). I found no sign that UM's velocity is of another kind.

Termination line: review of TNG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
