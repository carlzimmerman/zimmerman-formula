# WBM9 departures and choices made after the criteria

**Before any real speed was read**

1. The free term that follows the law's extra speed is smoothed as a curve in pull (fourth order), because the middle speed of one pair over 256 skies is itself noisy.
2. `wbm9_strong.py` was run on the real strong pairs without a trial of the whole program on a made-up sky; the fit it uses had passed C1 and C2. The reading of the weak pairs was tried first (below).
3. The mean fit taken off the correction (zero within 0.03) comes from the first 96 main skies in the reading and from 128 in `wbm9_strong.py`. So the correction reads 1.159 / 0.608 in one and 1.145 / 0.602 in the other.
4. In check C3 the planted companions use WBM5's skies with a hidden star in every pair and in none, chosen pair by pair; 48 skies.

**After the strong pairs, before the weak ones:** nothing was changed. The reading program was tried on one made-up boosted sky; all canonical rows ran, then it was stopped in the alt rows to save time. Eight splits of the strong pairs are printed: the six of the criteria, random halves, and far against near.

**After the weak pairs were read:** `wbm9_after.py` (11 ways of choosing and balancing partners, all printed) was written because the two readings disagree and the row with all strong pairs moved. No vote.

No case ran with fewer skies than frozen (main and rows 128, planted 48, fresh 64).
