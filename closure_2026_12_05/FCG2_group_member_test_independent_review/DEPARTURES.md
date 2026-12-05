# FCG2 departures (append-only)

Criteria `FROZEN_CRITERIA.md` (da76d3228f).

- **D1 (2026-12-05, after the first run of fcg2.py, before REVIEW.md).** Added `fcg2_tab.py` -> `fcg2_tab.out`, information
  only, reading `fcg2.json` alone: (i) per reading and footing, the cross-tab of G10a FAILS / PASSES against "predicted D
  separated from the measured D at 2 sd"; (ii) the smallest |predicted D| among the physically reasonable cells (W1, W4,
  W5) that FAIL G10a, and among those that move at least one galaxy; (iii) the movers-only D (movers against their
  matched non-members) with an approximate sd, my primary bootstrap sd x sqrt(39 / n_movers), which is NOT a frozen
  error. Reason: the frozen "smallest |predicted D| among reasonable cells" is about 0 because some cells move only
  NGC5985, which has almost no points in the data test's low-acceleration window; the reader needs the same number
  restricted to cells where the reading also fails G10a. The first version of this tabulation was an uncommitted
  one-liner run after fcg2.py; its numbers are what `fcg2_tab.py` prints. It changes no claim word: the frozen rules in
  section 3 use only `fcg2.out` numbers.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
