# BLW3 departures (after CANDIDATES.md, 11bc71d7ba)

1. **Discs with a near neighbour are taken out** (760 / 757 of SYN15's 3,833 / 3,830). The bend table assumes a far neighbour. Tested with the geometry in full, it is right within 0.52 to 1.19 at 60 disc lengths and wrong in size and even in sign nearer than that (the neighbour's tide takes over). Decided after the first mocks, before the real fit. The first mocks, on all discs, gave 0.55 = 3.8 / 3.8 errors (3.2 / 3.3 with the mean matter); those rested on the near neighbours. The fit on all discs is printed as NOT SAFE.
2. **Neighbours to 6 Mpc (`main`) not run:** only the graded case to 25 Mpc. The machine was too busy; it was a side case.
3. **One mock line missed:** with the mean matter in the balls the stated error is a quarter too LARGE (scatter over error 0.75 to 0.77, line 0.8). With the scatter instead, 0.55 is still only 0.7 errors: NO POWER either way.
4. **No MUTATE for the disc fit.** With NO POWER a planted signal of the right size cannot change the word. The lane's MUTATE is `blw3_a.py` (wrong H, exit 1).
5. **S and the discs:** no fit. The push at 4 disc lengths over the centre was computed instead. S and the wide binaries: not computed.
6. **Repairs seen by controls:** the table of disc mass in large balls was too coarse and ended too early (caught by "large balls hold half the disc"); large circles are now straight edges with a curvature term. A first control, "a Plummer sphere far out obeys the law to 1 per cent", was wrong: sharp balls give 6.5 per cent more at 30 scale lengths. It is a property of the law (an independent sum over 2,500 points agrees) and the control was replaced.
7. **T(D)** in the disc test: approximate, balls counted only where the mean matter alone leaves the disc dense enough.
8. **The frozen words had a gap:** they did not foresee a row of (d) lost through the cut L rather than through a neighbour (Pal 4, Pal 14, NGC 2419 with sharp balls). It is reported as part of the price, on the first line.
9. `blw3_extra.py` is post hoc.
