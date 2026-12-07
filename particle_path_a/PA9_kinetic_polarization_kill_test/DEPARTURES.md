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

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
