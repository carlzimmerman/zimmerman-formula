# OKZ1 departures from FROZEN_CRITERIA.md (part A)

kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Information only; adopts nothing.

## Code bug fixed (not a departure)
- The first run stopped with a KeyError: `meas_stat` read the two R0 cells before testing for the radial-ratio
  statistics S6, whose cells are elsewhere. Fixed by testing for S6 first. No number had been printed past the checks.

## D1 (POST_HOC: written after the first run's numbers were seen; cannot turn a word)
- **What happened.** Check K1, as frozen, **fails**: with linear interpolation in R between the table's 8.0 and 8.5 kpc
  columns (the frozen rule), K_z(R0, 1.1)/2piG on the McMillan row reads 92.84 / 97.45 (ODF1) and 75.02 / 76.47 (RM-v)
  against ODF1's 92.7 / 97.3 and 74.9 / 76.3: 0.12 to 0.17 off, against a line of 0.1. ODF1's values come from its
  solver evaluated at R0 itself (`odf1_table.py`, `at(...)`), and a linear chord over 0.5 kpc of a convex profile reads
  about 0.16 % high. By the frozen rule the forecast is therefore **NOT READY**.
- **What was done.** The same program was run once more with a cubic spline in R (`OKZ1_INTERP=cubic`,
  `okz1_forecast_cubic_d1.out`): K1 passes (92.70 / 97.30, 74.88 / 76.32) and every check passes. Every number moves
  by 0.2 % or less (K_z), no n of S1 to S7 changes by more than 0.01, and S8 (information, estimated budget) by up to
0.05; the largest B-honest n(ODF1, RM-v) is 2.33 / 2.71 in both runs.
  The sabotage runs use the cubic spline. This is information only and, being POST_HOC, it cannot turn the frozen
  word NOT READY into a word of its own; it shows what the word would be.
