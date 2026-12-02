# DR4BLK1 W1: archive spot-check completed for all twelve chunks (lead's independent comparison)

Run 2026-12-02 at 16:23 UTC, after the logged-in archive fetch (step G3) had written its twelfth chunk (16:19 UTC).
An independent comparison written by the lead (not the lane's `w1_spotcheck.py`): each archive chunk
`real_research/data/widebinaries/dr4_extract/chunk_NN.fits` against the bulk chunk of the same `source_id` range, both
sorted by `source_id`; integers compared exactly, floats exactly with NaN matched to NaN. Read-only on both folders.
kappa = 1/2 FITTED; footings never pooled. Transport only: nothing here is a cut, a statistic or a verdict.

| chunk | archive rows | bulk rows | same identifier set | differing values (16 columns) | repeated identifiers |
|---|---|---|---|---|---|
| 00 | 348,035 | 348,035 | yes | 0 | 0 |
| 01 | 418,044 | 418,044 | yes | 0 | 0 |
| 02 | 397,938 | 397,938 | yes | 0 | 0 |
| 03 | 386,154 | 386,154 | yes | 0 | 0 |
| 04 | 404,198 | 404,198 | yes | 0 | 0 |
| 05 | 333,348 | 333,348 | yes | 0 | 0 |
| 06 | 376,896 | 376,896 | yes | 0 | 0 |
| 07 | 484,090 | 484,090 | yes | 0 | 0 |
| 08 | 469,782 | 469,782 | yes | 0 | 0 |
| 09 | 355,689 | 355,689 | yes | 0 | 0 |
| 10 | 473,754 | 473,754 | yes | 0 | 0 |
| 11 | 565,584 | 565,584 | yes | 0 | 0 |
| total | 5,013,512 | 5,013,512 | yes | 0 | 0 |

**Word for W1's spot-check (criteria B6): TRANSPORT IDENTICAL, all twelve chunks.** The base extract read from ESA's
bulk-download repository and the one returned by ESA's archive hold the same 5,013,512 rows with the same values. The
row order differs (the archive's chunks are not sorted), which is why the comparison is of row sets and values.

W1's readiness word as frozen stays NOT READY: B4 (`ipd_frac_multi_peak` stored as int32 in the bulk files); this
comparison shows the cast of that column changed no value. The chain is built on the archive chunks.

NULLs in the archive extract, as in the bulk one: `ruwe` 797,180; `bp_rp` 745,099; `radial_velocity` and its error
3,409,411 each; `pmra_pmdec_corr` 43.
