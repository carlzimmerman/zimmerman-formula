# SYN5 departures from CANDIDATES.md (5ea559d71a)

1. **K4, before any fit.** The control was coded as the mean over galaxies (-0.016 / -0.047, FAIL) while CANDIDATES.md says over all points. Coded as written, with GB1's cut on
   speed errors (10 per cent), it returns +0.027 / -0.001. No row changed: the two SPARC rows are the medians over galaxies that were fixed in advance.
2. **lov500's own error** is 0.018 (1.25 sd / sqrt 20), not the 0.026 written down, which is FLP1's error for a different quantity (cold over baryons). The floor hides the difference.
3. **bullet** uses the ledger's bcg1 row alone, not CAG6's mean of two (+0.501 and +0.498).
4. **tau rows in the second currency.** The CANDIDATES sentence "tau rows keep D" names no row and does nothing.
5. **The hud and agc114905 expected sizes** were on record; the look-elsewhere number 0.40 is an upper value for ten independent tries, and the ten are not independent.
6. **POST HOC, `syn5_posthoc.py`.** Splitting the rows into those with a measured error and those carrying CAG6's assumed 0.05, putting X-COP's two inner rows back, and the one-row-out list were
   all thought of after the frozen result was seen. They set no word.
