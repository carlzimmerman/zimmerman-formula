# XCS1 AMENDMENT A1: the same question on 140 galaxies

2026-12-22. Committed alone, before any slope of the enlarged sample was read. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.

## Why
The 46 galaxies of the frozen criteria cannot decide (c = 0.35 +- 2.30, CANNOT TELL; with the real scatter of 0.75 dex a planted c of 3.8 is recognised only 29 times of 100). The criteria say that the ATLAS3D table on disk holds no central speeds. That is true of the table I had opened, but a second one (`real_research/data/atlas3d_fj_table.tsv`, from Cappellari and others 2013) holds them.

## Not blind to
- The answer of the 46, which are part of the enlarged sample.
- Counts and speeds, seen in `xcs1_wide.py count` before freezing: 140 galaxies with a speed, 66 X-ray detections, 74 upper limits; 94 are new, 44 of them detected. Nine have both speeds: ATLAS3D reads 5 per cent lower, scatter 9 per cent. Speed and starlight are tied by 0.87, with 0.095 dex of scatter in speed at equal starlight.

## Changed
- **Speed:** ATLAS3D's speed inside the half-light radius where there is one (103 galaxies), matched by name; otherwise as before.
- **Sample:** all galaxies with a speed. Nothing else changes: same model, same starlight, same line 3.8, same words, same rule of two errors.
- **Errors:** half the 16 to 84 per cent range of 1000 bootstrap draws times 1.2. If on planted samples of this size (scatter 0.75, c = 0, 3.8, 6.6) the errors cover less than 55 or more than 80 per cent, the factor is reset to the planted scatter over the mean error before the real answer is read.

## Stress rows (FRAGILE if one changes the word)
The eight rows of the criteria, and: the 94 new galaxies alone; the galaxies in the Virgo cluster (ATLAS3D's flag) left out; speeds from ATLAS3D only; near infrared starlight and ATLAS3D's distances in place of blue light (L_X moved to the same distances), because blue light is a poorer measure of the star mass.

## Checks first
Planted c as above; the part of log v beyond its trend with starlight shuffled, mean c zero within 3 errors. If a planted 6.6 reads CLIMBS AS NEEDED fewer than 70 times of 100, the test is called WEAK.

**Expected, written now:** CLIMBS AS NEEDED 0.40, CANNOT TELL 0.30, CLIMBS TOO LITTLE 0.20, DOES NOT CLIMB 0.10.

**What may be said** stays as in the criteria: this tests the direction in the inner parts, not the amount far out. A climb was expected without the law. Many of these galaxies sit in groups and clusters, which can fake a climb.

Termination line: XCS1 A1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
