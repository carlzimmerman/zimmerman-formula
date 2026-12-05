# FCG1 departures (append-only)

Criteria `FROZEN_CRITERIA.md` (0516837f30).

- **D1 (2026-12-05, after the first run of fcg1.py, before RESULT.md).** Added `fcg1_diag.py` -> `fcg1_diag.out`,
  information only: (i) which of PD1's four G10a conditions trips in each failing cell (all-points rms, massive-tail rms,
  means), read from `fcg1.json`; (ii) at the primary cell of L-A and L-ACT, each mover's change in the weighted sum of
  squares, its Upsilon before / after the refit and the median Newtonian residual of its moved points. Reason: the first run
  showed every failing cell has the massive-tail rms over its line, and the reader needs to know which galaxies carry the
  rise. It changes no cell word, reading word, recommendation or data-test word; `gal_row` is exec'd from `fcg1.py`'s own
  source, unchanged.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
