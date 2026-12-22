# CLD03 departures from PLAN.md

**1. (2026-12-22T02:20Z, before any D number was seen) The stack-like fit failed KA4, so M500,MT is the primary XXL mass, as the plan orders.** Its noise scale came out at 0.955 +- 0.129 of the survey numbers (pass), but the stack of 136 gave M200 5.1 against the published 8.7 +- 0.8 (fail): the clusters that set the noise scale had been
chosen by high signal-to-noise, which biases it low. Repair, used only as the second statistic: the noise scale is set by the published stack of all 136 (1.455, error 7 per cent) and tested on the two class stacks (9.4 against 9.7 +- 1.0; 7.0 against 6.4 +- 1.1: pass). An error of mine in one unit factor (1e-12 for 1e12) was fixed at the same time; it does not enter the 5.1.

**2. (2026-12-22T02:20Z, before any D number was seen) The mock of cause (d) needs the papers' mass estimators, which the plan did not name.** eFEDS: mass expected at given count rate and redshift (scatter 0.30, correlated 0.63 with the gas, Chiu et al. 2022). XXL: mass expected at given temperature and redshift within the selected sample (scatter 0.30 in ln M).
The lean with these estimators is the one subtracted; the lean with true masses (selection only) is printed beside it.

**3. (2026-12-22T02:24Z, after the base and causes a, b, e, f were seen, before the joint D) H0 frame of the eFEDS gas.** Another lane reports that Bahar et al. publish the gas for H0 67.74. Both samples are now put in the 70 frame (gas x 0.921, luminosity x 0.937); it is its own line in the table and raises D. No gas-scale term of any kind goes into shifts.json (the other lane carries it); shifts_gas.json shows it and must not be added.
One XXL cluster without a luminosity is skipped in cause c (the first run stopped on it).
