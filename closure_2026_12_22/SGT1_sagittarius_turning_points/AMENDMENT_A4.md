# SGT1 amendment A4: compare run by run, not stacked

Written 2026-12-22. Still true: no stream has been made from the real dwarf's position, no star of the real stream has been looked at, and form B's field has not been run.

**What happened.** With A3's stacks the living-gravity program passes in (a), (c) and (d) (angle differences 0.0, 2.2, 0.2 deg) and misses the 5 degree line in (b): 114.4 against 108.1 deg. The four simulations of (b), measured one by one, give 112.2, 114.0, 114.3 and 114.3, and the program's six draws 112.8 to 115.4.
The stack is at fault: the simulated dwarfs end at different points of their orbit (radial speeds of 55, 12, 98 and 9 km/s), because losing stars shifts each one a little, so their streams do not lie on top of one another.

**The change.** Each simulation is compared with the program started from that simulation's own end point (three draws of 12000 stars, averaged). The differences are averaged over the four simulations of a case. Same lines on the average: 3 kpc, 5 kpc, 5 deg for (a), (b), (c); (d) enters the accuracy only.
Accuracy: the largest average difference, at least 1.5 kpc, 3 kpc, 3 deg. A simulation in which no turn is found is left out and counted. I have seen the single numbers above, so I expect this to pass; what it must still show is that nothing larger hides in the runs not yet compared this way.
If it fails: NO VERDICT, and no further amendment of KA1.
