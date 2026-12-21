# GDC1 departures and disclosures

1. **MUTATE did not reach its frozen line.** Permuting the published masses raises the rms of delta from 0.212 to 0.394,
   a factor 1.9 where the line asked for 2. Reason, found afterwards: RXCJ1516.5-0056 lies outside the DR1 half of the sky
   and has no exposure at the cluster, but the frozen sample rule asked only for exposure in the background annulus, so it
   stayed in with a value pinned at the grid edge (-0.60 +- 0.28) and set the rms by itself. Without it the rms goes from
   0.045 to 0.351, a factor 7.8, and D goes from +0.130 to +0.133. The frozen numbers and the word are left as they came.
2. `gdc1_annuli.py` and `gdc1_posthoc.py` were written after the word was known. They set no word.
3. X-COP's A1644 and A3266 have no usable exposure in the fit annuli (A1644) or none in this lane's own extraction
   (A3266, taken from RAW13b's stored profile instead).
4. No Lean certificate: the lane is a measurement, not a derivation.
