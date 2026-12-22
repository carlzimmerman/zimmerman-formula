# CSW addendum A1: the same grades on data that carry no LCDM halo model

2026-12-21, by Carl's decision of this date (no LCDM assumptions in a verdict; standing rule of 2026-10-10). Committed alone, before any graded number of
this lane was opened. Seen by then: only the counts of clusters below the switch (`csw_count.out`).

## What each input carries
| input | how the data side is made | class |
|---|---|---|
| KiDS (7 rows), HSC (2 rows) | measured shear around the clusters; no halo profile | **CLEAN** |
| X-COP (1 row) | gas pressure and temperature, hydrostatic balance; no halo profile | **CLEAN** |
| eFEDS (2 rows) | published mean mass relation turned back into a signal with an NFW halo and a concentration rule; bias from simulations | **LCDM HALO MODEL** |
| XXL, LoCuSS, CLASH, SPT | lensing masses from NFW fits | **LCDM HALO MODEL** |
| CCCP | published lensing masses; how much halo model is in them is not checked here | **treated as LCDM HALO MODEL** |

Smaller borrowings that stay in the clean rows, and are named in the result: star masses use a published relation in catalogue mass M500; gas is
quoted inside catalogue R500; the catalogue's M500 was calibrated in standard cosmology. Distances are converted to the framework's own.
Form B's side: law, a0, H(z) and 5.41 are its own (FITTED); the cold profile is the record's own zoom runs (ZN1); no NFW, no concentration rule.

## Grades
- **Headline = the 10 clean rows.** Same statistic, errors, words and lines as the frozen Parts 1 and 2, with the other 7 rows dropped in `cld_joint.py`.
- The frozen 17-row words are still computed and printed beside it, labelled "with LCDM-based masses".
- Part 3 (cluster by cluster) uses NFW masses only. Its word is printed with the label and **cannot be a headline**.
- KiDS rows are therefore re-run whatever the count (Part 1's "only if" is dropped).
- No comparison with standard cosmology is made anywhere in this lane.

## Expectation
The systems below the switch are mostly in XXL and eFEDS, so the clean rows will move little: NO CHANGE (85 %), and little power to limit the switch.
