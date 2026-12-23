# WFI14 amendment A2: the errors are in dex of DESI's scale and must be put on there

2026-12-22. Committed before any joint fit with measured errors was run and before any light, speed or number with them was looked at. The first runs were stopped; their files are set aside unread (`first_scale`). No word and no line changes.

**What was wrong.** The errors were added to the simulation's own star masses. But DESI's mass scale is squeezed against the simulation's at the heavy end: 11.2 to 11.7 there spans 11.42 to 12.21 in the simulation (WFI7's own table). So 0.10 dex of DESI's scale is about 0.15 dex of the simulation's. WFI13's 0.1, 0.2, 0.3 dex are dex of the simulation's scale; for the heavy class they are about 0.07, 0.14, 0.20 of DESI's.

**What is done now.** True simulated mass -> true mass on DESI's scale, by a rising curve found so that true mass plus error has DESI's own number of galaxies per volume; then the measured error is added there; then the matching by number as before. Slope of DESI's scale against the simulation's at 10.75, 11.05, 11.45: LOW 0.93, 0.86, 0.68; HIGH 0.86, 0.63, 0.42. This makes the same error count for more, so it helps the cause; it is right all the same.

Check (b) stays on the simulation's scale (0.082 dex is its own error there).

**One more row, shown only.** The left-over against the weighed masses has a core (0.109 red, 0.128 blue) and far-off cases (rms 0.169, 0.161). Far-off cases may be failed weighings, not wrong star masses. MID = LOW plus the core alone (0.105, 0.123 after the weighing's own error). It gives no word; if the word is CANNOT TELL it says to which side things lean.

**Expected now:** A PART 0.50, CANNOT TELL (LOW not enough, HIGH enough) 0.35, DO NOT 0.10, EXPLAIN 0.05.
