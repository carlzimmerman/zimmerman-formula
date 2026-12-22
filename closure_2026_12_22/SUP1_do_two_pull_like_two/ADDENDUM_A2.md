# SUP1 addendum A2: the lane run again with all star masses on one scale, and with five draws instead of one

2026-12-22. Written and committed alone, before any pair, single, forecast or shear on corrected masses was computed. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

**Why.** MSS1 (`../MSS1_one_mass_scale/RESULT.md`) shows that the DESI group catalogue gives star masses on two scales: galaxies with an SDSS redshift (Z_ASSIGNED_FLAG -1) are listed too heavy, by about 0.16 dex (red) and 0.1 dex (blue). SUP1 reads that column, and the red/blue label, which has the same fault. If pair members carry the flag more often than their singles, the singles are truly heavier than the members and Q reads too low.

**Counted before writing this (no shear):** the flag sits on 2.3 per cent of the pair members and 1.7 per cent of the drawn singles (red 1.9 and 1.5, blue 3.1 and 2.1). 3.5 per cent of the pairs have one such member, 0.6 per cent two. Below z 0.15 it is 15 per cent of the members and 11 of the singles; beyond z 0.2 next to none. The mean mass moves by -0.0033 dex for members and -0.0025 for singles, so the direct bias in star mass is 0.001 dex, 0.2 per cent. What is left to learn is what the change does to the pair list (equal size, lone) and to the simulated masses.

**A second doubt, also from MSS1:** its lane LVM1 owed 0.06 of its number to one lucky draw of random points. SUP1's published Q comes from one draw of singles, shifts and random points.

**The rerun.**
1. The programs run in a copy of the tree outside git. The catalogue there differs from the original in LOGMSTAR alone, on the 21,528 galaxies with flag -1 (checked). `sup1_law.py` reads no catalogue and is not run again.
2. **Control first:** the same copy with the old masses and the old seeds must give the lines of `sup1_real.out` back exactly.
3. **Five draws** for each set of masses: the published seeds, and four more in which only the two seeds change (catalogue 20261223 to 20261226, shear 12 to 15). The five are pooled (100 singles per member, 50 random points per pair) and graded by `sup1_grade.py`, unedited.
4. **The word to quote** is the one from the pooled draws on corrected masses. It replaces the published one, whichever way it goes. Shown beside it: old masses, one draw (published); old masses pooled; corrected masses, one draw; the scatter of Q over the five draws.
5. FRAGILE as in the criteria, section 6, on the pooled rows.
6. Checks (a), (b), (c) again on the pooled sums. With 100 singles per member the two halves of the picks share galaxies, so (b) loses its meaning; it is replaced by **(b2)**: the singles are split into two halves by galaxy, so that none is in both, and the sums of the two must agree within 3 errors. If (a) or (b2) fails: NOT EVALUABLE.
7. **One more row, no vote:** pairs with two DESI redshifts against singles with DESI redshifts only. It is free of both faults, masses and label, in the final sample. It drops crowded places, so it is not the fairer one.
8. **Second program:** `sup1_second.py`, unedited, on a catalogue built with the correction that MSS1's blind program made for itself.

**Not repaired:** the label. A third of the flag -1 galaxies labelled blue are red, which is about 0.3 per cent of the members; it only decides which singles they are matched to. Row 7 shows whether it matters.

**Expected:** the mass scale moves Q by less than 0.05. LEANS TO ADDING UP stays (0.6) or falls to CANNOT TELL (0.39), because the published number stands only 0.3 errors above that line. A lean the other way: below 0.01.

SUP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
