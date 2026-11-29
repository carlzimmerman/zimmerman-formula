# CLA3 amendments

Amendments to FROZEN_CRITERIA.md (sha256 in FROZEN_SHA256.txt). Each is dated, says whether it was written before or
after any graded number, and is disclosed in RESULT.md.

No amendment was written before the graded numbers: the driver and grader ran as frozen (one grader fix before any
number was seen: two dictionary look-ups made tolerant of a mass with too few runs, tested with output discarded).

## P1 (POST HOC, 2026-11-22 ~18:00 UTC, after cla3_grade.out; reported only, no word)

- cla3_grade.out gives NO VERDICT (KA4: two runs have NFW rms 0.0526 > 0.05, although both per-mass medians pass the
  fixed slope rule) and NOT RESOLVED (three of four ladder cells have a last step of 12.6-21.5 %). With no resolved
  value the frozen amount word and both MUTATE twins return "NOT RESOLVED"; the grader then printed "DOES NOT BITE".
  That is not a twin failing to bite: the twins could not be evaluated. Disclosed, not re-scored.
- cla3_posthoc_P1.py (reported only): (a) the amount word and both twins on the rung-0 fit (unresolved); (b) the same
  on the finest rung (D_fit x 10^L_2; sigma^2 = sigma_fit^2 + sigma_lad^2 + s_2^2); (c) fit sensitivity leaving out the two
  runs whose z 0 centre looks caught in a merger (9.4 draw 23, 9.0 draw 3). None of these changes a frozen word.
