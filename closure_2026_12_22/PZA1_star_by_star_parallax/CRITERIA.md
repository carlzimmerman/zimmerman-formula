# PZA1: our wide-binary value with Gaia's own star-by-star parallax correction

Written 2026-12-22, before the corrections were fetched. Post hoc and information only: the registered values (1.1375 canonical, 1.1575 alt) and the label UNDECIDED stay whatever comes out. No gate word moves.

**Why.** DR4PZ1 (3 December) shifted all parallaxes by one number, up to +0.048 mas, and found gamma-hat lower by 0.020 (canonical) and 0.0075 (alt). Gaia's DR4 table carries a correction for each star (`tentative_parallax_bias`, to be subtracted from the parallax), about -0.06 mas elsewhere in the record. It was never applied to our pairs.

**What is done.** For the 7,416 registered pairs (membership fixed), each star's parallax becomes parallax minus its own bias. Distance, separation, masses and speed are recomputed with DR4PZ1's formulas and read by a byte copy of the frozen pipeline, default seed. Pairs with a missing bias keep the median bias and are counted.

**Checks.** S0 (no correction) must give 1.1375 / 1.1575 exactly, else no number is given. MUTATE: the correction with the wrong sign must raise gamma-hat on both footings.

**Also reported.** The same with one shift equal to the median bias; the median bias and distance change; with the corrected distances, pairs that would now lie beyond the 250 pc limit (none expected, because all move closer) and a warning that pairs just beyond the old limit would now enter and are not on disk.

**Expected before the run.** -0.02 to -0.035 canonical, -0.01 to -0.02 alt.

**How it is said.** "With Gaia's own correction our value would read X (canonical) / Y (alt)". Never as support for or against any theory: hidden companions raise the value too (TRIP1: 1.03 for the published population). kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
