# WFI17 amendment A3: one check of A2 failed; the errors are calibrated before any real reading

2026-12-22. Committed before `wfi17_faults.py real` has been run at all. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**What failed** (`wfi17_faults_checks_first.out`, kept): 35 of 36 rows pass. DECADE, galaxies at 0.30 to 0.50, s planted 0: the 20 draws scatter by 1.62 of their own errors, the line is 1.5. That error is stated too small there: the sample is thin and the curve of chi-square is not a parabola.

**The mend, the same for every set and every fault, not for this row alone.** 100 draws (seed 77) at each of the two planted values give the scatter in units of the stated error; the larger of the two, if above 1, multiplies that set's error from then on. The lines of A2 stay as they are (mean within 0.7, scatter 0.6 to 1.5) and are judged on 100 fresh draws (seed 78) with the multiplied errors. If a row still fails, that set is left out of the joining for that fault, and RESULT.md says so.

Termination line: WFI17; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
