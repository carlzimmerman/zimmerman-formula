# FXG13 A6: departures from FROZEN_CRITERIA.md (a14d4ec77d)

- **D1 (c1 weighting).** The criteria weight the Sigma_crit n(z) factor F over each key's own clusters. The script
  weights it over all clusters in the key's band: 1.079 at every key. Because F lies between 1.038 and 1.149, an added
  arm ("c1 at max F (bound)") applies F = 1.149, the record's largest value, to every key. If even that bound does not
  pass, no per-key weighting can. It does not pass: M3 is +5.32 or more.
- **D2 (K2 bug, fixed before any graded number was read).** The first run compared X-COP under the 2-halo arm at
  f* 0.0615 with the base at f* 0.034. That is the wrong reference, because X-COP moves with f*. The check now compares
  each arm with the base at the same f*. The run was stopped and redone in full; `run_main.txt` is the rerun. The
  grader was not changed.
- **D3 (beside).** The canonical chain calls `grade_clusters` twice per cell (n 1304 two-halo evaluations, against 652
  for alt). This is the record's own call pattern and leaves the keys unchanged.
