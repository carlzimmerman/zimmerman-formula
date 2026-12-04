# MWR1 DEPARTURES (append-only)

## E1 (2026-12-04, during the first calibration run; no MWR1 estimate of a0 or of the band had been computed)

Criteria section 5 defined the distance-scale mode as (V_x1.02 - V_x0.98) / 2. The two bracket files have the same 36
bins but stretched radii (each bin's R moves with the distance factor), so a V difference at fixed bin mixes the radius
change into the velocity. The mode is instead the half-difference of each bracket file's ln-residual
ln(V^2 / R) - ln g_model(R) at its own radii, with g_model the footing's reading-A curve at s = 1, applied to the headline
bins as a multiplicative factor on V. Seen at this point: only an assertion failure (the radii differ); no number.
