# DR4ZX1 departures (append-only)

## D-ZX1-01 (after the first run, before RESULT.md): an information block for TZa with a finer kick calibration

The frozen rule picks the kick ceiling sigma_hi from a 14-point grid, "closest to the central c_s". For U the grid's closest
point (5.0 km/s) planted c = 0.193 against c_U = 0.265 (3.0 km/s gave 0.380). So the frozen TZa's U companions carry a
smaller rise per unit level than the c the rule subtracts, which pushes TZa's R0 slightly negative and makes TRACKS a little
easier to reach. The frozen TZa stands as run (9 of 10 TRACKS, PASS). Added, as information only: the same twin with sigma_hi
found by bisection to |c - c_s| < 0.005 (U 4.04 km/s, c 0.263; V 5.47 km/s, c 0.128), on twin seeds j = 4 (not used by the
frozen twins). Result: TRACKS 9 of 10 on both footings. This block is the only change to `zx1_run.py` after the first run;
the rerun reproduced every other printed line identically (checked with diff). The fine block does not enter any word.

## D-ZX1-02: one extra small output

`zx1_strata_cells.npz` (about 4 KB: per-stratum Delta, sigma and Newton means per bin, both samples) is written to the lane
folder for later lanes; it is not named in criteria section 11. No word depends on it.
