# TWR1 departures

## D1 (post result, MUTATE run only): G3 rows are skipped when the window is closed

The first MUTATE run (`run_mutate.log`, kept as written) printed every check and word:
- K1, K0b and K2 FAIL;
- every window is CLOSED;
- every word is NOT EVALUABLE.

It then crashed in the G3 block, before writing `twr1_MUTATE.out` / `.json`. G3 evaluates the window's ends and centre.
With the mutated window inverted, the upper end (1.6e-40) lies below T_host, so the screening radius became a complex
number.

The fix adds one guard: if the window is closed, G3 has no rows. It changes nothing on an open window, so the main run's
path and numbers are unaffected; the main run was not rerun. MUTATE was rerun to write its outputs
(`run_mutate2.log`).
