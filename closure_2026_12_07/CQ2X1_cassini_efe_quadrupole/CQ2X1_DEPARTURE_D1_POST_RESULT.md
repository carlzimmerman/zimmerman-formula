# CQ2X1 departure D1 (POST RESULT)

Written after `cq2x1.out` showed that controls C3 and C4 missed their frozen lines. The frozen word stands:
**GRADER FAILED** on both footings. D1 is a separate reading. It does not overwrite the frozen word.

## What missed

- **C3.** Milgrom 2009 Table 1 gives exact-AQUAL mu_2 values to two digits. S-A is +10.9 % above them at eta = 1 and 2
  (0.1109 vs 0.10, 0.1330 vs 0.12). The line was 10 %. At eta = 1.5 and 3 it passes (+7.2 %, +6.9 %).
- **C4.** At eta = 3 and 5, mu_40 / Eq. 26 = 1.33 and 1.39. The line was 25 %.

## D1 checks (`cq2x1_d1.py`, `cq2x1_d1.out`)

- **(a) Solver defect or reference precision?** The independent solver S-B (f24's `aqual_solver_2026.py`, a
  different discretisation and boundary treatment) gives 0.1132 and 0.1341 on the same mu_2 rows. That is within
  2.1 % and 0.8 % of S-A. Both solvers sit about 11 % above Milgrom's two-digit 2009 numbers. The gap is between both
  of the record's solvers and Milgrom's 2009 solution, not a defect in one solver. Both solvers also reproduce ARA3 and
  f24 and pass the grid ladder (0.22 %).
- **(b) C4 was mis-specified.** Milgrom's Eq. 26 is the large-eta limit of his *surrogate* (phantom-density) q-tilde,
  not of exact AQUAL. His own Table 1 puts exact AQUAL above the surrogate for mu_inf by a factor of 1.20, 1.25 and
  1.48 at eta = 1, 1.5 and 2. AQUAL mu_40 at 1.33 to 1.39 times Eq. 26 lies inside that pattern. mu_40 also only
  approximates mu_inf. The frozen C4 compared an exact-AQUAL solve against a surrogate formula; that error is in the
  criteria, which I wrote.
- **(c) Robustness.** The standing-law Q2 is divided by the largest control miss (1.39) and read as a downward
  systematic:
  - canonical: 3.114e-26 / 1.39 = 2.24e-26, 2.49 times the 9.0e-27 line;
  - alt: 3.480e-26 / 1.39 = 2.50e-26, 2.78 times the line.

  **D1 WORD, both footings: FAILS CASSINI, ROBUST TO THE CONTROL MISSES.**

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
