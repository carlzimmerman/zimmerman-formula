# GFC1 result: globular-cluster outer dispersion excess against the Galactic field strength

Criteria `FROZEN_CRITERIA.md` (origin b2ec9fa111), forecast 97ba9614f2, script and departures D1-D6 committed before
any result (2e496a53eb locally), D7 (fetch only). Post hoc Amendment A1 (`AMENDMENT_A1_MIXTURE.md`) committed alone
before any A1 number. Data: 27 Gaia DR4 cones (G < 19.5, RUWE < 1.4), fetched logged in through the DP9 hook on the
owner's "Yes, run it" (2026-12-03/04, sha256 in `fetch/gfc1_fetch_log.txt`; FITS not in git). kappa = 1/2 and 5.41
FITTED. Footings graded separately, never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Newton is LCDM's own
prediction for these clusters and is also form B under CQ2's MOVE reading. No line says the data confirm, support
or rule out a theory.

## Frozen word: NEITHER / NEITHER (canonical / alt), and it measures field stars

| | canonical | alt |
|---|---|---|
| slope b (REST 1, Newton 0) | -2.98 +- 0.40 | -2.53 +- 0.34 |
| K1, T1, T2, M1, M2 | all PASS | all PASS |

The frozen membership (median start, 3 sigma_tot, iterated twice) found the cluster in 7 of 25 cones only. In the
other 18 the "inner dispersion" is 1.7-37 times Baumgardt's central sigma0 (M4 39 km/s against 4.7; BH 140 86 against
2.3; every bulge cluster 50-98 km/s): field-star kinematics. The twins had no field stars, so they could not see it.
The word is printed as frozen; it does not describe the clusters' gravity.

## Amendment A1 (POST HOC): NOT EVALUABLE / NOT EVALUABLE

Cluster + field Gaussian mixture over both bins. 19 clusters pass the sigma0 screen and the member counts; only 3 of
them carry a predicted excess above 4 % (4 needed), because the mixture swapped labels in the three richest,
cleanest cones (NGC 104, 5139, 6752: cluster fraction 0.03-0.08, sigma_in 6.5-8.5 x sigma0), exactly where the
frozen method had worked. Information on the 19: slope b -0.16 +- 0.55 / -0.16 +- 0.46 (rule word would read
NEWTON FOLLOWED), intercept -0.12, chi2 184 / 17.

## Information only (post hoc, no word): the union

A1 where it passes, the frozen value for its three label-swapped clusters (which passed the same sigma0 screen at
x 0.85-1.02): 22 clusters, 5 above 4 %, 4 below 2 %.

| | canonical | alt |
|---|---|---|
| slope b | -0.13 +- 0.45 | -0.14 +- 0.38 |
| from REST's 1 | 2.5 sigma | 3.0 sigma |
| from Newton's 0 | -0.3 sigma | -0.4 sigma |
| sigma_b scaled by sqrt(chi2 / dof) (chi2 185 / 20) | 1.38 | 1.17 |

The scatter between clusters is three times the error budget, so with the scaled error neither 0 nor 1 is excluded.
The dispersion ratio does not track the Galactic field at the stated errors; the slope sits at Newton's 0.

## The common offset (information)

Every cluster's outer / inner ratio sits about 12 % below the isotropic Plummer Newton reference: weighted mean
y = -0.129 +- 0.007 (form B REST's mean prediction +3.8 % / +4.5 %). This is an offset of the reference, not of
gravity: real clusters are tidally truncated and somewhat radially anisotropic in their outskirts, and both lower
the outer dispersion against an untruncated isotropic Plummer model (DRX1's red team: anisotropy -16 to -19 %). It is
common to all clusters and the free intercept takes it, as designed.

## Reading for the record

GFC1 does not find the outer-dispersion excess following the Galactic field that form B's REST reading predicts. The
only reading that grades cleanly under the frozen rules is NEITHER, and it is a membership failure. The post hoc
mixture is NOT EVALUABLE by one cluster; the post hoc union puts the slope at Newton's 0 and 2.5-3.0 sigma below
REST's 1 with the stated errors, but the unexplained cluster-to-cluster scatter (chi2 / dof 9) leaves both inside
about 1 sigma once it is counted. A decisive version needs a membership that works in both rich and field-dominated
cones (a mixture with the cluster component anchored by parallax and colour-magnitude position) and a Newton
reference with a tidal (King / LIMEPY) profile, frozen before a re-run.

## Files

`gfc1_run.py` / `gfc1_results.out` / `.json` (frozen); `gfc1_a1.py` / `gfc1_a1.out` / `.json` (A1);
`gfc1_a1_union_info.py` / `.out` (information); `fetch/` (scripts, log); `forecast/`; `DEPARTURES.md`.
