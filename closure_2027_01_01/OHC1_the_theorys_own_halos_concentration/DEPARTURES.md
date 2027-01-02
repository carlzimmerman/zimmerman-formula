# OHC1 departures

## Departure 1 (2 January 2027, before the regrade)

The first grade (kept as `ohc1_FAULTY_grade_departure1.out`) turned the stored cold pull into SI with UNL3's own `Q.A0`. That value is in the program's internal units, not m/s^2. The stored number is already the cold pull over a0, so every g2 came out near 1e14 and every NFW fit stopped at its bound, c = 316. The word of that grade and its sabotage come from this fault, not from the runs.

The fix: multiply by UNL1's `A0` in m/s^2, the same a0 that UNL1's `c_top` and D0 a0 use. No run is redone; the 169 runs are read again as stored. Written down before the regrade.

OHC1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
