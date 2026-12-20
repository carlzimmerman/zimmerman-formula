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

## D2 (2026-12-20, after both runs and the robustness check; before any variant number exists): the new outer anisotropy rests on a few stars far above escape speed; two post hoc variants, information only

**What the two runs gave (frozen words unchanged by this entry).** As frozen (float ids, 607 stars with proper motions):
RR Lyrae s = +0.128 +- 0.082, LEVEL (FRAGILE) on both footings; BHB s = -0.165 +- 0.054; 55-80 kpc beta NOT USABLE.
Exact ids (1,445 stars): RR Lyrae s = +0.102 +- 0.063, LEVEL (FRAGILE) on both footings (d_B 3.00 / 2.90, d_L 3.45);
BHB s = -0.019 +- 0.075; 55-80 kpc beta measured for the first time, -0.235 +- 0.259 (N 99).

**What the check found (`ocr1b_beta_check.py` / `.out`, committed before its run).** The outer value is not robust.
The two outer bins each hold three stars whose Galactocentric-rest tangential speed (two sky components) is 566 to
1,011 km/s, with errors of 21 to 48 km/s: 1,011 / 617 / 566 km/s on 40-55 kpc and 975 / 720 / 700 km/s on 55-80 kpc.
The inner two bins (1,115 stars) have none above 328 km/s. Under the fitted model itself (dispersion near 100 km/s per
component plus errors) the expected number above 500 km/s among 99 stars is about 0.002; three are seen. Such speeds
are two to three times any escape speed at these radii, so these are most likely not halo stars at the assigned
distance (a star nearer than assigned has its speed overstated in proportion). Without the three fastest the lane's own
fit gives beta = +0.330 +- 0.145 on 55-80 kpc, and with the error terms times 1.3 it gives +0.350 +- 0.168; an
estimator that shares no code with the fit gives -1.14 +- 0.73 on all 99 stars and -0.001 without the three fastest.
The frozen RR Lyrae route has a tangential-speed cut (800 km/s, criteria section 3). The frozen BHB route has none,
and the twins contain no contaminants, so no gate could see this.

**Two post hoc variants (information only; no word of OCR1 or of this lane changes).** `ocr1b_variant.py` runs
`ocr1_exactid.py` unchanged except that BHB stars whose tangential speed exceeds a cut lose their proper motion for
the beta fit (they stay in the line-of-sight sample, as any star without a proper motion does):
- V800: cut at 800 km/s, the number the frozen criteria already use for the RR Lyrae route.
- V500: cut at 500 km/s, which removes the six stars listed above and no other (the next fastest are 487 and 481).
For a Gaussian population with the fitted dispersion a cut at 500 km/s removes about one star in 10^5, so the cut
itself does not move beta; what it removes is the tail.

**What I had seen when writing this.** Everything in both runs and in the check output. Not blind in any sense.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
