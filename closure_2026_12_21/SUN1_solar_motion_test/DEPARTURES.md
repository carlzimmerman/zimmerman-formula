# SUN1 DEPARTURES
- D1. KA2 failed as frozen. The first guess, distance scatter, was wrong: the offset stays with perfect distances (`sun1_posthoc.py`, P1). The cause is the weight built from the observed speed (`sun1_ka2.py`). Words are graded on the frozen fit;
  the repaired one gives the same words. One of the four repaired mock sets is still outside 2 sigma (+0.29 +- 0.09).
- D2. KA3 first compared the response with itself and passed trivially. It now compares the 15.6 km/s step with an independent 5 km/s step, and fails for the Cepheids (0.68 against 0.5).
- D3. The needed speeds were first a straight-line extrapolation (225.0, 233.6, 233.8, 242.5). They are now solved on a grid (224.4, 233.8, 234.0, 242.7), which is what the criteria define. No word changed.
- D4. The frozen error of the shape, bootstrap plus zero point, is 0.8 km/s for the Cepheids and leaves out streaming. RESULT quotes the post hoc sector jackknife (3.5). Both pass the frozen line.
- D5. The frozen pulls leave out the error on the excess. RESULT prints both versions and calls alt's word fragile.
- D6. The first run's SOURCES and OWN STARS rules were one-sided; they now use the absolute distance, as the criteria say. The output did not change.
- D7. The giants' solar fit first started at 7 kpc instead of 6. No cell there holds 100 stars, so the result is the same.
- D8. Section 0 of the criteria quotes the inner Cepheids at -0.8 and -6.4 without the drift term; with it, as used here and in GDL1, they are +0.3 and -5.3.
- D9. `sun1_posthoc.py` and `sun1_ka2.py` were written after the frozen numbers were read and carry no word.
