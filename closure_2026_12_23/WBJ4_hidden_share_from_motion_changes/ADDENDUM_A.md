# WBJ4 addendum A: hidden stars that the pair finder itself removes were counted

2026-12-23. Found by WBM1's audit. **The word stays FEWER THAN ASSUMED in both samples; the shares rise.**

**The fault.** `wbj4.py` predicts how often a pair with a hidden star changes its motion. It counted every hidden star of the published mix. But the pair
finder drops pairs that move too fast, and the hidden stars that kick hardest are the ones whose motion changes most. Of the kicked
pairs 12 per cent (near) and 14 per cent (far) would never have entered the catalogue.

**The repair.** `wbj4_cut.py` counts a made-up pair only if its orbital speed plus the kick stays below the cut.

| | near | far |
|---|---|---|
| share, as first published here | 0.044 +- 0.010 | 0.063 +- 0.019 |
| **share, with the cut** | **0.054 +- 0.011** | **0.085 +- 0.025** |
| inner orbits from 1 day / hidden stars dark | 0.070 / 0.045 | 0.110 / 0.070 |
| WBJ1 and TRIP1 assume | 0.179 | 0.179 |

**The slow hidden stars again.** `RESULT.md` gave their distances without a stored output. From the same program, for hidden stars of the published mix with
periods over 30 years: middle orbit size 31 au near and 34 au far; beyond 0.1 arcsec from their host on the sky 69 and 45 per cent,
beyond 0.5 arcsec 24 and 12 per cent. These replace the sentence "typically 34 au, three in four, a quarter" there (it used orbit
size over distance; this uses the distance on the sky at a random moment). Not counted: whether Gaia would already have seen the wide ones.

Information only; adopts nothing; kappa = 1/2 FITTED.
