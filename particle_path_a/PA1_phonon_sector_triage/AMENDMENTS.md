PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA1 amendments and POST HOC notes

None of these changes a gate word in RESULT.md.

## A0: a disclosure of a code fix (not POST HOC on any graded number)

The first run of `pa1_derive.py` exited 1. Two checks had wrong target expressions written into the check code:

- **D1b.** The check compared d2L/dP2 with -(a + y)^2/(a K_sf). The correct value is -K_sf (a + y)^2/a^2, and the
  script printed it.
- **D7.** The check asked sympy to prove positivity with `.is_positive`, and sympy could not decide it. It was
  replaced by an exact comparison with y (y + 2a)/(K_sf k'' (a + y)^2) and y/(K_sf k'' (a + y)).

The derived expressions that were printed were the same in both runs. Only the comparisons changed. No graded number
had been computed when the fix was made: pa1_numbers.py and pa1_sparc.py had not yet been run.

## A1: POST HOC readings (reported, not graded)

- **G6 split.** Candidate C's SPARC rms alone (0.0556 / 0.0583) is inside the 0.110 line. The fail comes entirely from
  the median U (0.39 / 0.34). This reading of where the fail sits was made after seeing the numbers. The frozen word
  is FAIL / FAIL.
- **G5b on alt.** Delta_dyn = 0.1495 sits 0.0005 under the 0.15 line, so alt's "CLEARS ON PAPER" is fragile. A
  different source-redshift convention would move it. G5's word does not depend on it, because G5a fails.
- **The time measurement.** An earlier draft of this file doubted the `/usr/bin/time` line in run_sparc_time.txt
  (0.17 s real). A direct re-time gives 0.19 s. The grader is vectorised over 175 small files, so the figure stands:
  under 0.2 s, about 50 MB peak RSS.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
