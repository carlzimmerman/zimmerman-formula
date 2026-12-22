# LSC1 departures and disclosures

- **D1. Redshift route.** The criteria planned a mean-shift recipe because the KiDS-Legacy n(z) was thought not to be on disk. It is (the team's
  cosmic-shear release, also read by KL1). It is used directly, which needs no ratio R. The R = 1 bracket is kept as "mean shift only".
- **D2. KA3 could not be run.** KiDS-1000's n(z) files are gone from disk. M3A1's stored factors are used for the KiDS-1000 rows. The stand-in (KA3b)
  showed that M3A1's code puts a Z_B lying exactly on a bin edge into the upper bin; KiDS's bins include their upper edge. On the Legacy inputs that
  lowers the factor by up to 0.024, so M3A1's KiDS-1000 factors are probably a little too small as well. That would only raise the signal further.
- **D3. Distances.** A first full pass used a standard flat distance table in the factor. The stacks were made with the record's own table, so everything
  was rerun with that one from empty caches. No word changed. Gate cell +1.908 / +2.040 became +1.894 / +2.029.
- **D4. KP is close to its line with 200 mocks.** One early run failed (scatter off by 0.305, line 0.30), one passed. Sixty batches of 200 show 3 % of
  them fail by chance. With 4000 mocks it is off by 0.21: PASS. The mocks carry shape noise only, so they scatter less than the quoted error, which also
  holds real differences between clusters; with 0.15 dex of those added it is off by 0.06.
- **D5. "No boost factor" is an empty sweep** in RT20's convention, where the boost weights data and template alike. A row with the boost on the data only
  (the gate grader's convention) was added: +0.067 +- 0.037, NO VERDICT.
- **D6. Not in the frozen list, all reported as such:** the gate card's cell and the 0.034 cells on calibrated shear; the reverse choice of scale; the
  chi-square of the three KiDS mass groups; the neighbours' ceiling (DR6's +1.5 %: +2.25 / +2.30); the per-tile leakage cells and the two tests of them;
  the KiDS-1000 over Legacy comparison on the same clusters (+0.017 +- 0.019 dex).
- **D7. The HSC shift's error** is added to each HSC row on its own, as frozen. The shift is common to all of them, so the rows are not independent.
- **D8. Source numbers.** 0.212 +- 0.082 is from version 1 of arXiv 2402.08456; the published page could not be opened. The 30 % / 4 sigma figure is quoted
  second-hand from arXiv 2504.01076. KiDS-Legacy's shear biases were read through a page summary of arXiv 2503.19441 Table 1.
- `lsc1_inject.py` reads the KiDS-Legacy and KiDS-1000 catalogues (read only) into scratch folders; `tmp/` is not committed. It refits only the tiles near clusters
  and does not redo the random points; its per-cluster shears and templates follow the stored ones (correlations 0.92 to 0.94). Order: calib, sets, kids (`jobs.json`), scale, form C, form D, tile,
  inject (needed by the last set, LEG_binR).
