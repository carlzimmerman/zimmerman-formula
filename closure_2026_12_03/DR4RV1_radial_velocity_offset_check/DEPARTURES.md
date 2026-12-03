# DR4RV1 departures from FROZEN_CRITERIA.md (append only)

**D0 (disclosure).** A smoke run of `rv1_run.py` with 3 bootstrap resamples was made after the criteria commit to test the code.
Its point values were seen (k_RV well below 1 at f_err = 1, c_sys = 1, and very sensitive to f_err and c_sys). Every change below
was made after that smoke run. None changes the model, the selection, the statistic, the thresholds or the words.

**D1.** Bootstrap B = 80 instead of 200 (wall-time budget of the lane). Bisection range for k widened from [0.2, 3] to [0.02, 4]:
in the smoke run some mid-pool fits fell below 0.2 and returned no value. Bootstrap resamples with no solution are dropped and
counted (n_boot_ok in the json).

**D2.** Added information rows (no word uses them): k_PM by the same code on every sample U pair at 0.3-30 kAU, without the
both-RV requirement (sample U's v_perp magnitude, which equals this lane's common-frame sky speed to 0.01 % median where both RVs
exist), split close / mid / all, pairs without both RVs, and both-RV pairs with no error cut. Purpose: to see whether the
radial-velocity subset carries the sky-plane offset at all.

**D3.** Second-path k grid widened from 0.70-1.50 to 0.30-2.00 (step 0.005) before the second path was run, because the smoke
run's median-fit values spanned 0.4-1.5 across the bracket rows.
