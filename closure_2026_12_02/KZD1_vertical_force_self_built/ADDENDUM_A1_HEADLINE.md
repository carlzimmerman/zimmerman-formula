# KZD1 ADDENDUM A1: the headline statistic, its forecast, and the scored cells (frozen before any DR4 row)

Written 2026-12-02 and committed before any DR3 or DR4 row of this lane exists on disk (the DR4 fetch is queued behind
the release chain's G5 fetch; the DR3 mirror has refused every job). Asked by the owner through the lead session:
"i need some crispy differentiation" and "choose and freeze the statistic with the largest forecast separation between
form B and LCDM ... After data, no new statistics". Adds to FROZEN_CRITERIA.md; edits nothing in it. kappa = 1/2 and
5.41 FITTED; footings never pooled. Adopts nothing.

## 1. The plain answer first: no vertical statistic separates form B from LCDM

Form B's vertical rows are the bracket of three readings (decision 2026-11-24b). Two of them, RM-v and RM-phi, put the
law's cold component in a **round** distribution. LCDM's halo predicted in advance (LFL1) is also round, with nearly the
same mass inside 10 kpc. On the frozen predictions (kzd1_predictions.json, sha 11ff66f7) every vertical shape statistic
tried gives RM-v and the predicted halo the same value to within 0.0-0.5 forecast sigma:

| statistic (model frame) | RM-v vs predicted halo | RM-phi vs halo | PD vs halo |
|---|---|---|---|
| K_z(R0, 2.0) / K_z(R0, 1.1) | 0.3 / 0.1 sigma (canonical / alt) | 0.85 / 0.6 | 1.85 / 1.8 |
| Sigma_dark(<2.0) / Sigma_dark(<1.1) | 0.0 / 0.0 | 0.0 / 0.0 | 2.2 (before the baryon degeneracy; see 2) |
| K_z(R, 2.0) radial ratios, R = 10-13 over 6-8 | 0.0 | 0.0 | 0.5-0.9 |
| K_z(8, 2.0) / K_z(8, 0.5) | 0.2 / 0.1 | 0.5 / 0.4 | 0.9 |

Forecast sigma: the full pipeline run on a 1.05e6-star tilted mock with DR4-like errors (bootstrap + every systematic
of section 4, the tilt term as in 3 below). **The forecast separation of form B (its bracket) from LCDM is below
2 sigma on every statistic, and is zero wherever the bracket's round readings are inside the halo band.** A DR4 vertical
measurement cannot be a crisp form-B-versus-LCDM win. What it can do is separate a **disc-like** cold component (PD, the
phantom disc; a retired reading, history only) from a **round** one (RM-v, RM-phi and LCDM alike), at about 1.8-2 sigma.

## 2. Headline, frozen

**H = K_z(R0, 2.0) / K_z(R0, 1.1)**, both cells at R_model = 8.122 kpc (R_meas = 8.178). It cancels the baryon
normalisation, the distance scale to first order and most of the tracer-density systematics, and needs no baryon
model. Frozen bands (hull over the five census s values; the halo over four masses x five s):
canonical RM-v 1.202-1.204, RM-phi 1.172-1.175, PD 1.116-1.121; alt RM-v 1.212-1.216, RM-phi 1.183-1.187,
PD 1.118-1.123; predicted halo 1.221-1.237 (footing-independent). Forecast sigma_H = 0.054.
- The dark-column ratio H2 = Sigma_dark(<2.0)/Sigma_dark(<1.1) is printed as secondary only: the measured value moves
  from 1.67 to 2.06 across the census baryon band (stars x 0.895-1.105) while every model's value is fixed near 1.79
  (round) or 1.31 (PD), so its baryon degeneracy is larger than its separation. It is compared per s, as Sigma_dark.

**Labels for H (per footing, never pooled; KZD1 lane labels, not registered):** d = distance to a band in sigma_H.
- Form B vs LCDM (LFL1's scalar rule, F = the bracket): **B PREFERRED** if d_F <= 2 and d_LCDM >= 3;
  **LCDM PREFERRED** if d_LCDM <= 2 and d_F >= 3; BOTH EXCLUDED if both >= 3; else **LEVEL**. Forecast: LEVEL.
- Disc vs round (information; PD is retired, history only, no weight for the adopted theory): DISC PREFERRED if
  d_PD <= 2 and the round set (RM-v, RM-phi, halo) d >= 3; ROUND PREFERRED the reverse; else LEVEL. Forecast: at a round
  truth, d_PD about 1.8-2.6; at a PD truth, d_round about 1.8. Neither label is likely to be reached.
- Robustness as section 6 of the criteria (both tracers, the four R0 values), else NOT DIAGNOSTIC (cause named).
- **Error for H:** the bootstrap plus every systematic of section 4 and the departures, except that the tilt term is
  varied by h_sigma = 2.5 and 5.0 kpc only (the T = 0 run is excluded for H: twin T2 shows T = 0 biases K_z by 10.7 %
  median and the measured tilt term is not zero, so T = 0 is not a credible alternative). Every frozen quantity of the
  criteria keeps its frozen error rule, T = 0 included.

## 3. Departures recorded with this addendum (also in DEPARTURES.md)
- **D5 (owner's words, relayed by the lead session on 2026-12-02: "Yes, use login"; and "start the DR4 download NOW,
  even while build_catalog.py runs"):** the DR4 fetch runs logged in through the DP9 hook, one async job at a time,
  after any release-chain fetch has finished, and no longer waits for build_catalog.py. No credential value is read or
  written by this lane; only the path variable is passed.
- **D6 (forced by twin T2):** twin T2 (tilted mock) **FAILS as frozen**: median |bias| 3.06 % against the 3 % bar;
  K_z(R0, 1.1) +1.11 % (inside 2 sigma and 5 %), K_z(R0, 2.0) -1.69 %. The failure comes from inner cells at |z| = 2
  (R 5: -18 %, R 6: -7 %) where the spherical-alignment derivative of the tilt term is off, and from the 0.5 kpc cells.
  The scored MW12 vector is restricted to the nine grid cells both twins recover within the 5 % floor:
  (6, 1.1), (7, 1.1), (7, 2.0), (8, 1.1), (8, 2.0), (9, 1.1), (9, 2.0), (10, 1.1), (10, 2.0). The R0 cells pass both
  twins. Every other MEASURED cell is printed as information. **This restriction is chosen from the twins, so a pass of
  T1/T2 on these cells is by construction and is not independent evidence for the method.**
