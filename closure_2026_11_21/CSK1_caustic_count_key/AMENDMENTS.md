# CSK1 AMENDMENTS (FROZEN_CRITERIA.md is not edited)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

## A1 (POST HOC: written after the first run's numbers were read; implementation of KA4 only)

The frozen KA4 reads "R_1 / R_fold = 1.000 at every tabulated z". The first script checked it over EVERY series point
to 1e-9, which is stricter than the text, and printed FAIL (largest 2.5e-3). The deviation sits at log M_b 6.5 only
(10 series points near z 5.06, both footings), a mass no gate of this lane reads; at XJ1's tabulated redshifts it is 0.
The script now checks the frozen text (XJ1's `at_z` rows, |R_1 / R_fold - 1| < 5e-4, i.e. "1.000" to the printed digit)
and prints the series-level number beside it. No gate, line, label rule or twin changes. The first run's output is kept
as `run_main_first.txt`.
