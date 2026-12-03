# DR5F1 departures (append-only)

- **D-F1-01 (twin P, ladder S1, after the run).** Twin P fails as frozen for S1 on both footings and both error settings: the
  detection rates match (58 vs 58 canonical, 54 vs 54 alt at DR5 errors, e = 1), but the mean R0 is destroyed by runaway fits
  (mean of order -1e11, mean sigma of order 5e3). With every companion removed the cells no longer spread in contamination, so
  the ladder's slope is not identified (DR4CP1's D-CP1-01). The median sigma(R0) is 0.0099. Nothing is changed; the failure is
  printed, and every S1 row at e >= 0.95 carries it. The other statistics pass twin P; twin Z passes everywhere it was frozen.
- **D-F1-02 (stream tags).** DR4CP1 did not record its `--tag` values; they were found by matching its first saved H0 sky
  (main 91, twins 92, both samples). The gate's bit-identity check then passed on every saved array.
