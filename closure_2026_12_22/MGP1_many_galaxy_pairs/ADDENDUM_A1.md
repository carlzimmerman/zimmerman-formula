# MGP1 addendum A1: the lane run again with all star masses on one scale

2026-12-22. Written and committed alone, before any speed, forecast or score on corrected masses was computed. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

**Why.** MSS1 (`../MSS1_one_mass_scale/RESULT.md`) shows that the DESI group catalogue gives star masses on two scales. Galaxies with an SDSS redshift (Z_ASSIGNED_FLAG -1) are listed too heavy. MGP1 reads that column. In its mass range (log 10.6 to 11.4, z 0.02 to 0.13) they are 13 per cent of the galaxies, too heavy by a median 0.15 dex (red) and 0.10 dex (blue).

**What it touches.** (1) Which real pairs count as equal in size, inside the mass range, and lone. (2) The mass that each speed is scaled to. (3) The simulated galaxies' masses, which are set by the number of DESI galaxies above each mass; so also the simulated pairs, their weights and the forecast.

**The rerun.**
1. The programs run unedited in a copy of the tree outside git, on MSS1's corrected LOGMSTAR. It differs from the catalogue in that one column only, on the 21,528 galaxies with flag -1 (checked). In order: `mgp1_forecast.py` and `mgp1_grade.py` on both footings, `mgp1_time.py` (3.8 Gyr, D8), `mgp1_after.py`, `mgp1_shift.py`.
2. **Control first:** the same copy with the old masses must give the published lines of `mgp1_grade.out` back exactly.
3. Same rows, same lines (3 and 5), weakest voting row counts.
4. **The word to quote** is the one with both faults mended, corrected masses and 3.8 Gyr, and it replaces the published one, whichever way it goes. The score with 4.2 Gyr is given beside it. If the control (no slow fall) reaches 3, the word is NOT EVALUABLE, as in the criteria.
5. FRAGILE is judged as in D10: the mark stays if, without the widest ring, the weakest row falls below 3.
6. **Second program.** The blind reader's programs run again unedited, on the correction that MSS1's own blind program made for itself (the two corrections differ by 0.014 dex rms in red and 0.019 in blue). Check (h) is read again: ratios within one error, forecast within 0.07, same words. If the words differ, the milder one is kept, as before.

**Not repaired:** the red/blue label is on two scales too. Here it only enters rows that do not vote, and the choice of which shift a galaxy gets.

**Seen before writing this:** all published numbers of the lane, among them the row "DESI redshifts only", which drops pairs with such a galaxy (5.07 at mu_K 0 with 4.2 Gyr) but not the fault in loneness or in the simulated masses; and MSS1's corrected rerun of CLF4's step B.

**Expected:** CANNOT TELL stays on both footings (0.85); mu_K 0 stays STRAINED (0.8); no slow fall stays ALLOWED (0.9).

MGP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
