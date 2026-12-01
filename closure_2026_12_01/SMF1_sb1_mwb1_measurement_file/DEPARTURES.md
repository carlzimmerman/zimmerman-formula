# SMF1 departures from FROZEN_CRITERIA.md (3181e05a15)

- **D1, twin 3 (post hoc, information only).** Twin 1 (bins to 30 kpc) did not bite because SB1's DR3 curve has no bin
  between 27.5 and 30 kpc. `SMF1_MUTATE=3` (bins to 35 kpc) was added to `smf1_build.py` after that run; it changes only
  the twin path (`R_MAX`), not the scored path. It bites. It does not change the frozen word (NOT READY: twin 1).
