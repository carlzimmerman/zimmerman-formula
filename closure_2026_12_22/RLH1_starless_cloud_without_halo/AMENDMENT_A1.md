# RLH1 amendment A1 (after the first run; its numbers were seen)

**What happened.** Check K1 failed. With the authors' halo (7.49e9 Msun, concentration 5.72) the program finds gas hundreds of times too dense at the centre, for all three shielding fits. K2 fails the same way. K3 (0.9957, 0.0000) and K4 (14.10 against 14.04) pass. The frozen rule says: if K1 fails, no word is given. **It stands: RLH1 gives no word.** What the first run printed for the law (chi^2 6.05 / 6.06 for 3, growth time 8.3 / 8.0 Gyr) was seen before this page was written, so everything below is a reading.

**Why it failed (looked into before this page).**
- One factor, 0.72 on the depth of the authors' halo, returns all seven printed numbers within 25 per cent (shielding fit A; root mean square 10 per cent). So the shares, columns, beams and units are right.
- The gas is not hotter than the table: an own calculation from atomic rates (`rlh1_temperature.py`) gives 1.03 to 1.12 times the table for their background and 0.80 to 0.99 for HM12.
- The depth is right too: with no factor the program puts the critical halo mass (gas needed = the cosmic share, concentration 10) at 5.3e9 Msun; the same authors print 10^9.7 = 5.0e9 (arXiv:2603.05597).
- So the fitted halo masses do not follow from the printed table and equations. Their older example (5e9 Msun, 11.4) needs a factor 0.775, which is what one gets if a mass is taken in units with h where it should not be (0.6777^(2/3) = 0.771); Cloud-9's needs 0.71. We do not know the cause and do not claim one.
- The law's cloud contains no halo, so this factor does not enter it. It does enter every halo mass and concentration quoted here.

**What is run now.** (1) The law again with shielding fit A, the one that returns the printed numbers (the first run had picked B by a rule that means nothing when all fail). (2) The law with the own temperature curves (HM01-like and HM12, above 10^-4 per cm^3; the table below) and with the table 1.2 times hotter. (3) The halo with its concentration held to the cosmic relation (median 13, scatter 0.16 dex, the values quoted in arXiv:2608.04362), which leaves one free number, as the law has. (4) Cloud-9 and the two M51 clouds beside the line. (5) The blind second program, unchanged.

**How it may be told.** Reading HOLDS, STRAINED or FAILS by the frozen lines, always with "no word: the known answer failed as written". If the reading changes between the runs in (1) and (2) it is called FRAGILE. Nothing about halos being ruled out.
