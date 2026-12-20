# OCR1B DEPARTURES (append-only; each entry written before the number it affects)

## D1 (2026-12-20, while the as-frozen run was still running; before any number with the change exists): the frozen code loses Gaia source ids to floating-point rounding

**As frozen (reported first, always).** The as-frozen run prints
"HB DR4 proper motions: 2228 of 6327 DESI BHB rows have exactly one probable DR4 match" and
"RAW1 nominal sample 1495 stars, 607 with usable PMs" (the 2026-12-02 run, on the file's DR3 proper motions, had 1,444).
That run is left to finish and is reported as the as-frozen reading, whatever it says.

**The defect.** `read_csv` turns every numeric column into float64. Gaia source ids are 19-digit integers, larger than
2^53, so float64 cannot hold them: the cross-match file's `dr3_source_id` values are rounded before `hb_sample` casts
them back to integers and looks them up against the DESI file's exact integer ids. Checked directly, outside the
lane's code (ids read as exact integers from the same two files): the cross-match holds 5,457 DR3 ids, each with
exactly one probable match; 6,323 of the 6,327 DESI rows match one of them; after a float round trip only 1,932 of the
5,457 ids are unchanged and only 2,228 rows match. So the as-frozen run drops about two thirds of the stars that the
frozen sample rule (criteria section 3: a star keeps its DR4 proper motion if exactly one probable match exists) keeps.
The twins could not catch this: mock stars carry no source ids, and the 2026-12-02 run never read the cross-match.

**The change (machinery only).** A second copy, `ocr1_exactid.py`, differs from `ocr1.py` in one function and one
call: the cross-match file is read through `read_xm`, which calls `read_csv` and then replaces the two id columns
(`dr3_source_id`, `source_id`) with exact 64-bit integers. No other line changes: sample rule, beta fit, likelihoods,
draws, seeds, brackets, scorers and words are as frozen. The diff is committed with the copy, before its run.

**Outputs.** Both runs are kept. The as-frozen run's files get the suffix `_asfrozen`; the exact-id run's files get
`_exactid`. The exact-id run is the one that applies the frozen sample rule as written; it is post hoc in the sense
that the defect was found after the as-frozen run had started printing.

**What I had seen when writing this.** From the as-frozen run: the two lines quoted above and its beta lines on the
reduced sample (20-30 kpc 0.663 +- 0.032, N 360; 30-40 kpc 0.707 +- 0.049, N 116; 40-55 kpc 0.472 +- 0.107, N 89;
55-80 kpc NOT USABLE, N 42, error 0.48, median tangential error 37 km/s). Not its BHB fit, its RR Lyrae fit or any
word. Nothing from the exact-id run, which does not exist yet.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
