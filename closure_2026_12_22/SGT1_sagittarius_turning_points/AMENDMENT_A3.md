# SGT1 amendment A3: a sturdier turning point, and a reference that is quiet enough

Written 2026-12-22. Still true: no stream has been made from the real dwarf's position, no star of the real stream has been looked at, and form B's field has not been run.

**What happened.** KA1c passes on the first set of simulations (a, b, c: differences up to 1.6 kpc, 2.3 kpc and 4.6 deg) and FAILS on the second set, because the reference itself jumps: the same simulation of case (c) with other random numbers gives angles of 114.5 and 94.2 deg, and one leading turn is not found at all.
With 6000 stars a few thinly filled bins decide where "the largest value" sits, and the arm's far end, climbing to its second turn, can be mistaken for the first.

**The changes, the same for the sky and for every computed stream.**
1. The arm is searched only 50 to 230 deg from the dwarf, seen from the Galactic centre (the first turn). For the sky the frozen longitude windows do this.
2. The top bin is found on averages over three neighbouring bins, each bin weighted by its own error; the parabola is weighted the same way and is centred again on its own top four times. Bins need at least 8 stars. Window (25 deg to each side) and bin width (5 deg) stay as frozen.
3. The reference of KA1 is four simulations of 6000 stars with different random numbers, laid on top of one another, for each of (a), (b), (c), (d).
**Same lines:** 3 kpc, 5 kpc, 5 deg for (a), (b), (c), against six draws of the living-gravity program laid on top of one another; (d) enters the accuracy only. Accuracy: the largest difference, at least 1.5 kpc, 3 kpc, 3 deg. In the fits the three numbers of a field are averages over draws, so that random jumps are not fitted.
If this fails: NO VERDICT, as in A2.
