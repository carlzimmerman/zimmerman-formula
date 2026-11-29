# HRE1 AMENDMENTS

## A0 (2026-11-23 UTC, code fixes only; no criterion, threshold, cell or word rule changed)

1. hre1_derive.py, check TX_log_divergence: the first run compared `limit - oo`, which sympy returns as nan. The check
   now tests `limit == oo`. The limit itself (oo) was the same in both runs. No other check changed.
2. hre1_numbers.py, negative_layer (MT3 / KA4): the first run crashed before printing any number (solve_ivp's event
   root-finder at the M -> 0 square-root singularity). The layer is now integrated in u = M^2, which is regular there.
   Same equations, same start values, same stop condition (M = 0).

Note: hre1_numbers.out contains LSODA step-size warnings written by the Fortran solver during the A+ shooting at
mu r_M = 1000 ("solver will continue anyway"). The crossing radii scale as 1/mu across mu r_M = 10 / 100 / 1000
(1.0072 / 1.00072 / 1.000072 R_k in the first cell), as the quarter-wavelength bound requires. The graded lines are
also in hre1_numbers.json ("log").
