# DSB2 amendment, 27 December 2026: the second half of K3 asked for something that is not true

Written after the first run stopped at K3 (`dsb2_FIRST_RUN_STOPPED_AT_K3.out`) and before any graded number of this lane was
computed; the program stops before grading when a known answer fails. K1, K2, K4 and the first half of K3 had passed.

**What failed.** K3 asked that at L = 0.01 the table give the closed law within 0.003 dex for bodies of every mass. It missed by
0.062 dex.

**Why the test was wrong and not the table.** The stiffness is felt through L^2/(2 p r^2), the size of its term over the law's
own, and not through L alone. For the lightest bodies in the test (y = 10^-6.5, lighter than any satellite) the law's pull p is
so small that the term is 9 per cent of it even at L = 0.01. The record's own solver (D10's `iso_1d`), which shares no code with
this lane, gives the same difference there: -0.0630 dex at log y = -6.5, -0.0194 at -5.5, -0.0060 at -4.5, and below 0.002 from
-3.5 up.

**K3 as amended** (its first half stands): at L = 0.01 the table must agree within 0.003 dex (a) with the closed law, for bodies
in which that term is at most 0.003 of the law's own at the half-light radius; (b) with the record's own solver at log y =
-6.5, -5.5, -4.5 and -3.5.

Nothing else changes: rows, budget, seeds, L*, words, sabotage.

Termination line: DSB2 amended before any graded number; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
