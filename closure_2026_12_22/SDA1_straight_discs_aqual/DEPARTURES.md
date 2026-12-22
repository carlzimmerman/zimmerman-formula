# SDA1: where the run departs from FROZEN_CRITERIA.md

Written before the real fit was opened (known answers and mocks only). Later additions are dated below the line.

1. **"CLF4's equations with the charge set to zero" (section 3)** is an argument, not a run. Without a charge the equation has no quantity with a memory: the field follows from where the ordinary matter is now. CLF4's fall a = g - p M_tau/(M_b + M_tau) gives g for M_tau = 0 (Lean), and nothing is left that could move against the disc.
2. **Neighbours nearer than 10 kpc** are moved out to 10 kpc in check 2, and softened by 10 kpc in the histories of check 1. SYN14 softens by 3 kpc.
3. **The pull is read off spheres** between 0.1 and 0.5 of the nearest neighbour's distance and averaged.
4. **Neighbours are smoothed** over the solver's angular resolution (12 multipoles) in both forms, so the ratio compares like with like. Check (d) compares the QUMOND number with SYN14's own program: median 0.984.
5. **The histories use the canonical a0**; for the other values of a0 their level is fitted to that value's own pulls.
6. **SEEN cannot be reached** through the larger of the two errors when a real signal is there (SYN14, departure 10). This rule is SYN14's and kept; the likelihood error is printed beside it.
7. **Added check, not in the rules** (`sda1_m33.py`, suggested by the reading in `PRIOR_ART.md`): the M33 set-up of Banik et al. 2020. Rings in the QUMOND form give -0.07 to -0.10 kpc at 10 kpc, their simulation about -0.15, their hand formula -0.061: right direction, too stiff if anything. It sets no word.
8. **Standard curve, neighbours' pull.** The rule goes by the median size (0.991, 0.992: kept). Along the disc's axis the slope is 0.955 / 0.959. Putting that in would lower this curve's distances from 0.55 by about 4 per cent.
