# MBF lead's departures from FROZEN_CRITERIA.md

L1. **MBF1 split in two, before any number.** The frozen table (section 8) gives MBF1 the whole solution. To run the
analytic and the numerical parts at the same time, the lead split it before any MBF script was written or any number
seen: `MBF1_solution/` keeps the equations, the linear analytic solution, controls C2-C4, the rows table (section 5) and
the Lean certificate; `MBF3_nonlinear_time/` does the non-linear deep-regime numerics, time-dependent, from both
starting states. MBF2 (blind) is unchanged. The comparison rule of section 7 applies between MBF2 and both MBF1 and MBF3.

L2. **Common table for the comparison.** Before any number, all three agents were asked to write f on the same grid
(M = 1e10, 1e11 Msun; r = 1, 3, 10, 30, 100 kpc; w = 0, 46, 230, 370, 600 km/s; per footing, per mu_K, per starting
state) so the agreement lines of section 7 can be checked row by row.
