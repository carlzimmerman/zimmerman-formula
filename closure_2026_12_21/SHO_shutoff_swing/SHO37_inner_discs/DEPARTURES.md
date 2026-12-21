# SHO37 departures from PLAN.md

1. **Published-type estimator corrected after its first real numbers were seen.** The first version labelled points of simulated curves inner or outer with the catalogue's flat speed, which belongs to the real curve.
   A simulated curve scaled by its drawn distance or inclination was then mislabelled, and the round relation alone gave D = -0.062. Now every curve, real or simulated, uses its own flat speed (same recipe as the catalogue,
   checked on the real curves: ratio 1.000). First result -1.30 +- 0.86, corrected +0.79 +- 0.73: **the fix moves the number across 1/2**, within its error. The version in which simulated points keep the real labels is listed too (+0.94).
   First-run files are in `firstrun/`.
2. **A second sealed set of mocks was added.** The fit to the real curves gives a much larger and longer-correlated noise (f 0.155, r 0.98) than the planned mocks had (0.06, 0.70). The second set uses the real noise. The first set was
   re-analysed for the corrected published-type estimator with its kinds already open; the own estimator did not change.
3. **`s37_after.py` was written after the baseline was seen**: radial profile, effect of the e_V/V cut, link to SHO23's 506, SHO23's own mocks (planned), the external field inside the field term (planned), profile after smearing is undone.
4. Beam smearing uses a proxy beam from the sampling, as planned. The published curves may be partly corrected or come from optical slits, so the quoted shift is an upper range, not a measured bias.
