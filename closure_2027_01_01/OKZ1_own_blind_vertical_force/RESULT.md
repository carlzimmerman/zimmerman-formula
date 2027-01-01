# OKZ1 result: we cannot yet grade ODF1's flattened shape ourselves with Gaia. NO POWER OURSELVES (shown by a POST_HOC rerun; as frozen, NOT READY), on both footings

2027-01-01. [Frozen page, part A](FROZEN_CRITERIA.md) 63fef1c086, committed alone before any program; sha256
`c87f54b89e032a2afb8a15049109501baa4f36d54cbde838715c63dc07710d07`. [Departures](DEPARTURES.md): one code bug, D1 (POST_HOC).
**Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt,
never pooled. Cold dark energy, never a particle. **No new data read, no K_z computed from any star, nothing graded.**
A measurement of ours would be information only for G16 in any case (PRX1 D16 (ii) asks for a published analysis by a
Milky Way dynamics team).

## The words

| | canonical | alt |
|---|---|---|
| as frozen (check K1 misses its 0.1 line by 0.02 to 0.07) | **NOT READY** | **NOT READY** |
| D1, POST_HOC, every check passes (information, cannot turn a word) | **NO POWER OURSELVES** | **NO POWER OURSELVES** |
| best statistic, B-honest n(ODF1, RM-v) | 2.33 (S3) | 2.71 (S3) |
| the halo predicted in advance there, n(ODF1, halo) | 1.71 | 2.29 |

K1 missed for a reason that has nothing to do with the forecast: ODF1 quotes its solver at R0 = 8.122 kpc, and the
frozen straight-line reading between its 8.0 and 8.5 kpc columns comes out about 0.16 % high. With a cubic spline every
check passes and every K_z moves by 0.2 % or less. The linear run and the cubic run both give NO POWER OURSELVES.
Either way no candidate reaches 3 sigma, so part B (a blind measurement) is **not written** and the lane stops here.

**In plain words.** ODF1's shape and the round reading both make the same kind of vertical pull. What differs is how
much pull there is beyond the stars and gas at a given height: ODF1 adds about 30 to 40 Msun/pc^2 at 1.1 kpc, the round
reading 8 to 14, and LCDM's halo 15 to 17. To see that difference you have to subtract the pull of the stars and gas.
Once that is done, our best honest error is about 7 Msun/pc^2, against about 5.6 (canonical) and 6.5 (alt) needed for
3 sigma. **The total pull alone can never separate them:** across the five baryon rows the bands overlap (ODF1
71.1-92.7, RM-v 45.1-74.9, halo 71.2-84.7, canonical). Every shape ratio at fixed radius or height also overlaps.

## What made KZD1's error, and what is left after fixing it

KZD1's total on K_z(R0, 1.1) (14.1) was mostly (a), the parallax bias: DR4's tentative_parallax_bias has a median of
**-59.3 uas** over KZD1's 825,362 rows (16-84 %: -63.7 to -54.2 uas). KZD1 varied it by x0 and x2, that is, +-59 uas,
about four times the spread between independent checks of DR3's bright-star zero point. Next came (b), the tilt
(5.5, because it included a run with no tilt term), (d), the extinction mix (2.8), and (c), north against south (1.8).
In **B-honest** the zero point is known to +-15 uas, the tilt shift is halved, the other shifts are kept, and a 3 %
disequilibrium term is added per cell. That gives sigma(K_z(R0, 1.1)) = 6.0 Msun/pc^2, or 8 %. The parallax bias is then
no longer the largest term: tilt, extinction, disequilibrium and north-south are of the same size. Subtracting the
baryons adds 4.0 in quadrature. Ratios do not cancel the bias: it grows with distance, so it bends the density profile.

## The forecast (COMPUTED, `okz1_forecast.py`; numbers from the cubic run, the linear run within 0.2 %)

Bands: hull over ODF1's five baryon rows (ODF1 and RM-v). The halo is LFL1's contracted halo on CFG553's census
baryons, four masses x five s (K2b reproduces KZD1's frozen values exactly). No like-for-like halo on ODF1's rows exists
on record. Under B-honest: n = gap / sigma, canonical / alt.

| statistic | ODF1 | RM-v | halo | n(ODF1, RM-v) | n(ODF1, halo) | sigma needed for 3 |
|---|---|---|---|---|---|---|
| S1 K_z(R0, 1.1) | 71.1-92.7 / 75.3-97.3 | 45.1-74.9 / 46.0-76.3 | 71.2-84.7 | 0 / 0 (overlap) | 0 / 0 | none |
| S2 H = K_z(2.0)/K_z(1.1) | 0.98-1.12 | 1.10-1.21 / 1.11-1.22 | 1.22-1.24 | 0 / 0 (overlap) | 0.37 / 0.36 | none |
| **S3 E = K_z - K_z,b at (R0, 1.1)** | **29.7-35.8 / 33.9-40.5** | **8.2-12.9 / 9.1-14.3** | **14.6-17.4** | **2.33 / 2.71** | **1.71 / 2.29** | **5.6 / 6.5** |
| S4 Sigma_cold(<1.1) | 37.0-44.2 / 42.1-50.1 | 18.8-23.6 / 20.9-25.8 | 17.8-21.6 | 1.83 / 2.22 | 2.09 / 2.78 | 4.5 / 5.4 |
| S5 rho_cold, slab 1.1-2.0 kpc | 0.0036-0.0062 / 0.0040-0.0070 | 0.0082-0.0100 / 0.0092-0.0109 | 0.0079-0.0096 | 0.14 / 0.16 | 0.12 / 0.06 | 0.0007 |
| S7 E(2.0)/E(1.1) | 1.01-1.17 | 1.76-1.79 | 1.75 | 0.45 / 0.45 | 0.44 / 0.44 | 0.20 |
| S6 radial ratios (5 cells) | overlap | overlap | | 0 | 0.03-0.43 | none |
| S8 g_R(z)/g_R(0) (estimated budget) | 0.86-0.91 at 1.1 | 0.92-0.94 | 0.93-0.94 | 0.11-0.20 | 0.40-0.45 | 0.002-0.003 |

- Under **B-best** (zero point 5 uas, tilt x0.25, the other shifts x0.5, 2 % disequilibrium, baryon column +-2.5),
  S3 reaches 4.12 / 4.79 and S4 3.23 / 3.93. By the frozen rule, power that appears only in the best case does not open
  part B.
- **The halo sits with the round reading** in every statistic (n(RM-v, halo) 0.00 to 0.41). No vertical statistic
  separates round from halo, as KZD1's A1 found. A measurement that reached n = 3 on S3 would separate ODF1 from both
  at once.
- **Found on the way (COMPUTED, `okz1_colcheck.py`, a direct check of the Poisson column on the McMillan row, canonical):** ODF1's cold density at R0 is 0.051 Msun/pc^3 in
  the plane on the table grid (ODF1 quotes 0.058 from its finer solver grid). It falls to 0.0124 at 0.5 kpc, 0.0074 at
  1.0 kpc and 0.0056 at 2.0 kpc. Between 1.1 and 2.0 kpc that is **less** than the round reading's density. So ODF1's
  cold part does not fall off slowly: it is crowded near the plane. ODF1's RESULT calls it "falling slowly with height",
  and that wording is too soft. The near-plane excess is what separates it, not the density at large heights.

## What would reach 3 sigma (the needed precision and the data)

Needed: sigma(E) <= 5.6 Msun/pc^2 (canonical) and 6.5 (alt) at (R0, 1.1 kpc), which is about 17 % of ODF1's excess.
Two ways to get there:
- K_z(R0, 1.1) to 3.9 / 5.1 Msun/pc^2 (5.4 % / 7 %) with the baryon column at +-4; or
- K_z(R0, 1.1) to 5.0 / 6.0 with the baryon column at +-2.5.

What this takes:
1. The parallax zero point to about 5 uas. For example, red-clump or asteroseismic standard-candle distances for the
   tracers: 2MASS, APOGEE or Kepler/TESS cross-matches, calibrated inside the sample.
2. A tracer selection that does not depend on extinction (3D dust maps, or near-infrared magnitudes).
3. The tilt term measured with its own radial derivative.
4. North-south and phase-spiral (disequilibrium) modelling to 2 % or better.
5. A local census of stars and gas to +-2.5 Msun/pc^2 within 1.1 kpc.

This is B-best, reachable in principle from public data (DR4 plus 2MASS cross-matches at Heidelberg). But it is a
several-week pipeline with its own twins, not a fix to KZD1. A published DR4 vertical-force analysis by a dynamics team
with those controls would reach it too, and that is also what D16 (ii) asks for.

## Checks and sabotages

K1 fails as frozen and passes under D1 (see above). K2b passes: the halo reproduces KZD1's frozen json with a deviation
of 0. K3 passes: 14.08 against 14.10. Sabotage X1 (ODF1 replaced by RM-v): every n(ODF1, RM-v) is 0. X2 (no systematics,
stat / 10): the largest n grows from 2.3 to 107, far more than x3. X3 (shifts applied to the numerator only): the error
on H changes from 0.314 to 0.487, so the correlated shifts do partly cancel in the ratios when applied properly.
Rerun check (caches removed): output and json identical.

## Tags

- COMPUTED (sha256 in `SHA256SUMS`): every band, sigma and n; the bias median; the cold-density profile.
- FITTED: kappa = 1/2, 5.41, L*. The baryon rows are ODF1's, taken as frozen.
- ESTIMATED (declared on the frozen page, not measured by us): the B-honest and B-best scalings, the 3 % / 2 %
  disequilibrium term, the baryon-column and rotation-term errors, and the whole S8 budget.
- No Lean: no theorem is claimed here.

## Limits

- The error budget is KZD1's measured shifts, rescaled. It is not a new end-to-end mock of an improved pipeline, so
  B-honest is a judgement written down before the numbers. The word would change only if sigma(E) fell by 20 to 30 %.
- The halo is on CFG553's census baryons, not on ODF1's five rows.
- ODF1's bands cover the ordinary matter only through its five rows. The test that counts is ODF1 against its own band.
- Seen data were not graded here. Nothing in this page compares any model with KZD1's measured values.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`DEPARTURES.md`](DEPARTURES.md), [`okz1_forecast.py`](okz1_forecast.py),
[`okz1_forecast.out`](okz1_forecast.out) (frozen linear run), [`okz1_forecast_cubic_d1.out`](okz1_forecast_cubic_d1.out)
(D1), `okz1_forecast_sabotage_X{1,2,3}.out`, [`okz1_forecast.json`](okz1_forecast.json), `okz1_colcheck.py` and `.out` (the density profile), `SHA256SUMS`.
