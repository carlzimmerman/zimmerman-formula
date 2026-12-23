# OFC2: what the frozen page left open, and how it was settled before any real count

2026-12-22. Written with the programs and the checks, before the first real C, before any subtracted pair count was printed and before any X. The single rows' published numbers were known (the page lists them). Where there was a choice, the one kinder to the clock. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**Row C, clusters**
1. **Edge.** On 45 edges from 150 kpc to R200, evenly spaced in ln R, the clock's own constant P(R) follows from the cold mass inside R. The asked P is found between them by straight lines in ln R. If several edges have it, the one with the smallest A counts (kind). If none has it, the end of the range whose P is nearer, as the page says. Edges with no cold mass inside are left out.
2. **Offset and spread.** Planted standing halos have the **same n and P as the clock on trial**, not one fixed stiffness: 12 values of P per n, each cluster's own gas and stars, central depth set so that the cold mass inside R500 is the measured one. Used only if that mass is reached to 1 per cent and the edge lies between 150 kpc and R200; straight lines in ln P between them, held beyond them. A cluster with no usable halo takes the average of the others. (None was without.) For n = 2 and 3 a standing halo of the measured mass exists only in a narrow range of P, 37 to 80 usable of 144, so there the offset is mostly a held value.
3. **Errors along the radius:** OFC1's two readings, 300 draws each; the larger offset and the larger spread count (kind).
4. **Error of the mean** is the planted spread with the common 0.2, as the page says. The real clusters scatter more than that; a row with the real scatter is printed after the count, without a vote.
5. **Core mass 20 per cent lower:** the measured mass at 100 kpc times 0.8, the pull elsewhere untouched, as in OFC1.
6. The five clusters without stars, the gas beyond its last radius and the pull inside 30 kpc are as in OFC1.

**Row H, curves**
7. The count is OPR6's T of the rotation curves alone, (1 - 2A)/s^2, less its smallest value on the grid. That smallest value is at mu 0 on both footings.
8. Equal mu for another shape: the galaxy equation of CLF2 solved with 4 pi G times the clock's density in place of mu^2 Xi, inside and outside R_3. Outside, the clock carries no charge of its own but answers. Where the program finds no solution (clocks stronger than mu about 20) the clock counts as the strongest; that is far beyond the last graded value.

**Row P, pairs**
9. The missing forward runs at 6.3 and 10 **could be run**: WGH1's five forecasts on MGP1's own pairs for the true sky area, thirteen draws. 3.5 comes back exactly as WGH1 stored it, and WGH1's published scores to 0.007 (its weight had more digits). So MGP1's own differences were not needed.
10. **WGH1's rule for the draws is kept:** the smaller of the published draw and the mean of the other twelve. The subtraction and the smallest over the rows are made inside every draw. The mean is a mean of errors, not of squares (kind).
11. **What is subtracted.** The five data rows (all; z below 0.10; third galaxy 0.6 dex; 1500 km/s; DESI redshifts only) each have their own count without a push. The four forecast rows (held 3; lag; back first; halos times alpha) use the main data, so theirs is the main data's.
12. The row "halos times alpha" is run at 3.5, 6.3 and 10 only. Below 3.5 it is left out: WGH1's published scores come back without it.
13. **Push left over** = the clock's pull at that distance over the same without any answer of the clock, for CLF2's full equation round 1e11 Msun with the charge the law hangs inside R_3. 75 kpc lies inside R_3 (113.5 kpc). Averaged over the four distances first, then matched.
14. "Push matched at 200 to 500 kpc only" uses 275 and 425 kpc.

**The count**
15. P runs from 2e5 to 5e8 (km/s)^2 in steps of 2 per cent, and also takes the values that belong to the graded mu, where straight lines have their corners. Everything beyond the last graded mu is held, on both tables, as the page says. At mu above 10 this is kind to a stiff clock in row H; row C must be looked at there.
16. The curves' and the pairs' mu differ for n other than 1, each by its own match.
17. FRAGILE is counted apart for the two words.
18. **Check (b)** is made with 40 draws of the errors; the first draw and the one without errors must read WINDOW.
19. **Slow loops in C** (`ofc2_fast.c`), compiled into the system's temporary folder. The first version, plain Python, gave the same extra pull and the same push left over to three digits before it was dropped for speed.

20. **Addition, made before the count, beside the frozen word and never in its place:** the sum C + H + P is also read as a chi-square with two degrees of freedom (three data sets, one shared stiffness) and with three, turned into two-sided errors. For powers other than 1 the power is a second free choice, not taken off.
21. **The computer restarted during the preparation.** Finished tables on disk were kept, the others were made after it; the seeds are fixed. No count had been made.

**What a referee should ask, written before the count**
- **Are the rows independent?** No object is shared. Two things are: all three assume the same law and the same a0 inside each footing, and star masses enter all three. Their errors are treated as independent.
- **Is a squared count right for row C?** Its error is almost all the common 0.2, which is a judgement and not a measured spread. One common shift is one number, so C is the square of one number, as if that shift were Gaussian. A row with 0.3 is on the page.
- **P is a difference of two squared counts** (push against no push), not the misfit itself, and so is H. A difference can favour the push, then it is put at 0.
- **Taking the weakest of nine rows is kinder than any single row,** so P is a lower edge and not a fair middle value. The root of C + H + P is therefore not a plain number of standard errors.

**Written after the count**
- **The order was not kept.** The commit of programs, checks and this page before the first real X failed: the shared git lock was held by other sessions through all five tries, and the count started right after it in the same command. Nothing was changed between the failed commit and the count (file times: programs 20:02, this page 20:15:26, count 20:18:32), but git cannot prove it. They were committed at 20:23 as e12c6b82b8.
- `ofc2_after.py` was written after the canonical numbers had been seen. Its rows have no vote.

information only; adopts nothing; changes no gate word
