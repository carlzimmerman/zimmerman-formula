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

---
Added 2026-12-22, after the real fit was opened; none of these changes the word.

9. **Added check: chance errors in the forecast** (`sda1_scatter.py`). They pull A toward zero by themselves, and neither SYN15 nor the frozen rules allowed for it. The mocks could not show it: their truth is one of the same eight draws, without errors in masses or sizes. With 0.3 dex in each neighbour's mass, 0.2 in the disc's own, 0.1 in its size and 30 per cent of the neighbours missing, a true 1 is found as 0.67 +- 0.06 (0.93 from the few draws alone). With 0.55 lowered by that factor the word keeps 11.6 / 12.3 errors for the simple curve. The frozen numbers stay as they are; the paper gives both.
10. **MUTATE** changes the word through NO POWER, as in SYN14 (item 6 above): the planted bend comes back at 0.95 with a likelihood error of 0.03, while the sign-flip error grows to 0.3.

---
Added 2026-12-22, after a critical reading of the draft. Rules for what follows: `FROZEN_CRITERIA_ADDENDUM.md`, committed before the corrected fit was run.

11. **Disc sizes.** SYN14, SYN15 and the first fit here took R_d = half-light axis / 0.94. That is Desmond and Ferreira's own factor for an edge-on disc (they test 1.68 as a variant). The catalogue's axis (NASA-Sloan Atlas, SERSIC_TH50) comes from a flattened two-dimensional Sersic fit; the same fit on made-up edge-on discs gives 1.33, 1.57, 1.71 for heights 0.1, 0.2, 0.3 (`sda1_size.py`). The corrected fit (`sda1_fit2.py`) uses these. Items 9 and 10 above describe the first fit; their numbers are replaced by `sda1_scatter2.out` and `sda1_fit2_mutate_*.out`. The first fit's files are kept unchanged.
12. **Noise model changed after the first corrected mocks failed,** before any corrected real fit: widths by strength of the forecast, not by angular size (addendum, item 6). To find the cause I looked at how irregular the real discs are against the size of their forecast, without signs. It gave no hint of A, but it is a look at the data before the fit.
13. **The mock for a0 = 1.2e-10 did not pass:** a bend of 1 came back as 1.045 where 1.043 was allowed. This value has no vote; its real fit was run all the same and is reported with this note. On canonical and alt the same mocks came back as 1.042 and 1.043, inside by as little. A comes back about 4 per cent high at 1 on all three; the cause was not looked into. At 0 it comes back as 0.00. With straight discs A scatters 1.2 times the likelihood error; the sign-flip error, which is the one used, covers most of that (0.053 against 0.058 at height 0.2).
14. **The chance-error factor** (0.59) was computed with the canonical a0 and 400 discs, and used for all three values of a0.
15. **MUTATE, corrected fit:** the planted bend comes back at 0.95 by the likelihood (error 0.04); the sign-flip error grows to 0.2, so some rows say NO POWER and some SEEN. The word changes on both footings.
16. **Standard curve, neighbours' pull** (item 8) is still not put in. It would lower this curve's distances by about 4 per cent: 6.5 and 6.7 would become about 6.2 and 6.4.
17. **AQUAL pulls that failed.** The blind repeat showed one of its 24 discs where our reading of the pull is wrong (0.15 of the right size; the nearest neighbour is 7.6 Mpc away and the spheres reach far into the empty region). 204 of 3,966 discs have more than 10 per cent scatter between the spheres. The fit uses only medians and 16 to 84 per cent ranges over some 800 discs per class; without the 204 the median along the axis is 0.979 in place of 0.975. Not corrected.
