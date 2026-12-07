PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA9 DEPARTURES

## D1 (2026-12-06, POST RESULT, disclosed; committed alone before use)

**What happened.** On the first run of `pa9.py` (criteria 0df40ad278) the Part 1 controls misbehave on both footings:
- The planted single-valued H (0.36 X2 + one noise draw at each system's error) reads DIFFERENT on the D-E pair:
  -0.283 +- 0.102 canonical, -0.282 +- 0.102 alt. The E side has 6 matched systems at a per-system error of about 0.20;
  its single draw lands about +0.16 high, so one draw of noise, not the matching, makes the difference.
- The planted class offset adds +0.30 to the first class of each pair regardless of the sign of that pair's planted
  difference; on D-E it cancels the -0.28 draw and reads +0.017 (not DIFFERENT).
As frozen, the Part 1 word is **NOT EVALUABLE (control) on both footings**. That word stands as the frozen word and is
reported first.

**Departure.** A second reading, printed beside the frozen one and never replacing it: the two planted controls are read
as rates over 200 seeded draws (seeds 20261208 + k, k = 0..199) instead of one draw.
- planted H behaves if at most 5 % of draws read DIFFERENT on every evaluated pair (the shuffle control's rate);
- planted offset (+0.30 on the first class of the pair, on top of each draw) behaves if at least 50 % of draws read
  DIFFERENT on every evaluated pair.
Matching, statistics, the shuffle control and Part 2 are unchanged. Printed as "Part 1 word under D1".

**Known before writing D1 (not blind):** the real matched pairs on the first run, D-U +0.619 +- 0.040 canonical /
+0.620 +- 0.040 alt and D-E -0.226 +- 0.099 / -0.232 +- 0.098, both DIFFERENT; all other pairs NO OVERLAP. D1 can change
only whether the controls behave, hence only whether Part 1 reads NOT EVALUABLE or SAME BARYONS, DIFFERENT MISS. Part 2
words (KILLED for S1 and S2 on both footings) are untouched by D1.

## D2 (2026-12-07, POST RESULT, disclosed; committed alone before use; written by the coordinating session)

**What was wrong.** FROZEN_CRITERIA.md says a targeted look for "669 km" found nothing in the record, and RESULT.md,
pa9.py and pa9.json label 669 km/s "the pasted text's number; not found in the record". The record does hold this
scale: the joint's crossing speed, v*(0) = 668.53 km/s (canonical) / 807.93 km/s (alt), from JNT2
(`closure_2026_11_13/JNT2_crossing_speed_joint/`), printed in
`closure_2026_11_13/DSC1_joint_on_resolved_discs/RESULT.md` (KA-B) and quoted in FRD1's sealed PREDICTION.md. The look
searched for the string "669" and so missed 668.5. The pasted 669 km/s equals the canonical value to 0.07 per cent;
whether the pasted text took it from the record is not known.

**What it changes.** Canonical: 669 against 668.53, nothing material expected. Alt: PA9 ran the alt footing with the
canonical speed; the record's alt value is 807.93 km/s, which makes s smaller by (669 / 807.93)^2 = 0.686.

**Departure.** A second set of rows, printed beside the frozen ones and never replacing them: `pa9_d2.py` runs pa9.py
unchanged except for v* (668.53 km/s for the canonical block, 807.93 km/s for the alt block) and writes only
`pa9_d2_*` files. The frozen words (v* = 669 km/s on both footings) stand as the frozen words; the D2 rows are read as
"word under D2". Gates, classes, forms, controls and Part 1 are unchanged (Part 1 does not use v*).

**Known before writing D2 (not blind):** every number in pa9.out, in particular alt S2: C +0.0894 (inside the class
line) and the word KILLED (U, E). Direction stated before the run: a smaller s on alt moves the hot classes less, so
alt E and C should sit closer to the law's +0.189 / +0.435 than in pa9.out. Not known when this was written: any D2
number.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
