# MWS1 departure D1 (POST-RESULT, information only): MWR1's a0 grid widened

Written 2026-12-07 after the census rows were read. **Not blind.** Changes no frozen word.

On censuses N1 and N3 the MWR1 a0 posterior reached the top of MWR1's frozen ln a0 grid (4e-11 to 3e-10 m/s^2), flagged
EDGE in `run/N1/rows.out` and `run/N3/rows.out`. A truncated posterior misplaces the median and the 3-sigma ends.

D1 re-runs MWR1 (`run/mws1_mwr1_wide.py`) with the grid extended to 1.2e-9 at the same ln step (403 -> 680 points);
everything else as frozen. Outputs `run/<tag>/mwr1_wide.json` / `.out`.

| census | reading A median (frozen grid -> wide) | reading B median | words |
|---|---|---|---|
| McMillan (control) | 1.426e-10 -> 1.426e-10 | 1.174e-10 -> 1.174e-10 | unchanged |
| N1 | 2.932e-10 EDGE -> 3.822e-10 (z -14.2 / -12.3) | 2.874e-10 EDGE -> 3.335e-10 (z -12.0 / -10.2) | unchanged (both footings outside 3 sigma) |
| N2 | 1.506e-10 -> 1.506e-10 | 1.212e-10 -> 1.212e-10 | unchanged |
| N3 | 2.413e-10 EDGE -> 2.425e-10 (z -8.6 / -6.9) | 2.017e-10 EDGE -> 2.017e-10 (z -6.1 / -4.6; flag set by a far tail only) | unchanged |

The frozen words stand; the wide-grid numbers are the ones to quote for N1.
