# GWP9 departures and notes

First try (the rising switch):
- **D1, a harder ball.** The ball the page names (GWP6's) never leaves the calm state when the switch rises with the depth, so it tests nothing and passes. Before any galaxy was run a second ball was added that does cross the band (5e11 Msun of charge from 100 kpc round 5e11 Msun). It decides.
- **D2, the field needs a solver.** Plain passes over the nodes did not settle where the push depends on itself. Newton's method on the nodes is used, starting from the last answer; where that answer has ceased to exist the field is let relax to the next one, and the case is counted ("jumped").
- **D3, known answer (a) is not met to the letter:** with no rise a galaxy comes back within 0.022 dex and not exactly. The compiler rounds the longer line differently, and the throws are random, so the runs part. The cluster was not run. Neither matters, since (b) ends this try.

Second try (each charge carries its state):
- **S1, the hard ball without loss missed by little:** 0.0234 with 0.02 allowed ([first run](gwp9s_check_run1.out)). Its motion is 1,000 times the field energy, so a small error of step shows. Half the step gives 0.0023, a quarter 0.0008, another seed 0.0099. The check now takes half the step for this one case. Nothing else was changed.
- **S2, one row more than the page asks:** nodes and steps half as wide, for galaxies of 1e11 Msun and clusters at history 0.4. It counts for FRAGILE like the others.
- **S3, order.** Galaxies run first, then clusters and groups. The clusters' known answer (a) runs beside the vote and must pass before the grade.
