# Owner decision 2026-12-03: OORT1's third run goes ahead on the plain-text export alone

Recorded by the coordinating session, committed alone, before Amendment A3 and before any number is computed from the
CODE catalogue. Time of the owner's answer: 2026-12-04 UTC (the evening of 2026-12-03, local).

**What was put to the owner** (coordinating chat, after the third fetch stopped at a cap; `FETCH_LOG.md` third-fetch
section and departure D-OORT1-02 in `closure_2026_12_03/OORT1_oort_cloud_efe_test/`):

> "The actual data file is a plain-text export: 370 lines, 77 kB, inside every cap. [...] The search-results web page it
> came from is 7,612 lines of markup, over the 5,000-lines-per-file cap. [...] Run on the text export alone (my
> recommendation). Everything stays inside the caps as frozen. The export has no quality-class column, so the amendment's
> fallback applies: keep comets whose original 1/a is known to 20 x 10^-6 per au or better. [...] Either way I would add
> one check before the run: that the export's angles agree with the 2017 catalogue for the comets they share. [...]
> Run the comet test on the text export alone?"

**The owner's answer, verbatim:** "yes run it on the text export"

## What this authorises

- The third run of lane OORT1 uses one file only: `_external_data/oort1_comets_code/codec_results_original_preferred.txt`
  (sha256 96ab1ecd94cfe7f69749041a8c045c473bc36cca567f3e9612520350582eff94, 370 lines, 77,330 bytes), which is within
  every cap of Amendment A2.
- The quality rule is A2's last branch: keep comets whose original-1/a uncertainty in that file is at most
  20 x 1e-6 per au.
- One check is added before any statistic is computed: the export's orientation angles are compared with the 2017
  catalogue already held, for the comets the two share. Its pass line is fixed in Amendment A3, before the comparison is
  made. If it fails, the lane stops with no word.

## What it does not authorise

- The over-cap search-result page (`results_original_preferred.html`) stays unused. Its quality classes are not read
  again and enter no reading or sensitivity row. Departure D-OORT1-02 stands as written.
- No further download, no other host, no account, no log-in.

## What it does not change

- OORT1's frozen statistic, words and thresholds, and everything else in Amendment A2 (the control, the bound B, the
  word rule, the overlap reading, twins T1-T5).
- No registered Gaia DR4 word changes. Form B stays the adopted form, with rule 6 and the stiffness P9. Nothing is adopted.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled.
