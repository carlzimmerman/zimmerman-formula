# GFC2 result: globular-cluster outer dispersion excess against the Galactic field, re-frozen

Criteria `FROZEN_CRITERIA.md` (origin 41456a1bfd); script and departures D1-D6 committed before any GFC2 number
(local 4f2e29929d; D1 King clamp, D2 implementation, D3-D6 from an independent Opus review). Data: GFC1's 27 Gaia DR4
cones, every sha256 checked against GFC1's fetch log (no new fetch). GFC2 is NOT blind: GFC1's numbers on the same
data had been read (disclosed in the criteria). Run on the owner's "Yes, run it". kappa = 1/2 and 5.41 FITTED.
Footings graded separately, never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Newton is LCDM's own prediction
for these clusters and is also form B under CQ2's MOVE reading. No line says the data confirm, support or rule out a
theory.

## Frozen word: UNDECIDED / UNDECIDED (canonical / alt), every gate passing

| | canonical | alt |
|---|---|---|
| slope b (REST 1, Newton 0) | -0.18 +- 1.19 | -0.17 +- 1.01 |
| REML between-cluster scatter s_int | 0.084 | 0.084 |
| from REST's 1 / from Newton's 0 | 1.0 / -0.2 sigma | 1.2 / -0.2 sigma |
| gates K0, K1, T1, T2, T4, M1, M2 | all PASS | all PASS |

22 clusters in the fit (5 with predicted excess above 4 %, 4 below 2 %: EVALUABLE). The membership now works where
GFC1's failed: every fitted inner dispersion lies at 0.73-1.16 x Baumgardt's sigma0, including the three cones A1
label-swapped (NGC 104 0.81, NGC 5139 0.73, NGC 6752 0.84), and T4 recovers their planted sigma_in in 10 / 10 seeds.
Dropped: HP 1 and VVV-CL160 (no outer stars in the cone), Ter 1 (outer statistic 0.32), Ter 9 (EM not converged),
NGC 6540 (15 expected outer members).

The word is what the forecast in the criteria expected: the between-cluster scatter stayed at GFC1's level (0.084),
so sigma_b is 1.0-1.2 and neither slope can be separated from the other.

## What the King reference changed

The common offset fell from -0.129 (GFC1 against Plummer) to -0.046 +- 0.007 (y weighted mean against King): the
tidal truncation accounts for about two thirds of the 12 % shortfall GFC1 found, leaving about 4.5 %. It did not
reduce the scatter: per D1, 20 of the 22 clusters sit at the King model's largest r_t / R_h (W0 = 8.01), so the
reference barely varies between them (V2, every cluster at the catalogue median r_t / rh_l: b -0.18 +- 1.18, the same).

## Information (post hoc, written after the word was read; no word)

**The twins show a pipeline bias, cluster by cluster** (`gfc2_twin_noise_info.py` / `.out`, 20 planted-Newton mocks per
cluster, no scatter injected):

- The bootstrap error is adequate: the spread of mock y is 0.87 x the real stat_i (median).
- But the mean mock y is not zero in six cones where the cluster is a small share of the outer bin: NGC 104 +0.300,
  NGC 5139 +0.226, NGC 6553 +0.200, NGC 6266 +0.153, NGC 6656 +0.143, NGC 6304 +0.131 (outer cluster fractions
  0.03-0.18). Every other cluster is within 0.03 of zero.
- These offsets have an rms of 0.105 across the 22 clusters, about the size of the scatter s_int = 0.084 fitted on the
  data, and they lie along x (slope of mock mean on x_can +0.91, because NGC 104 and 5139 carry large x). That is why
  T2 (planted Newton) came back with mean b +1.11 / +0.94 and T3 (planted REST, no scatter) with +1.50 / +1.38, and
  why T3 read REST FOLLOWED in 0 and 1 of 10 seeds. T1 and T2 still passed because sigma_b is wide.
- It is not the mock's field pool (`gfc2_field_hole_info.py` / `.out`). Drawing the field from all bin stars weighted
  1 - q, instead of from stars with q < 0.1, gives the same offsets (NGC 104 +0.300, NGC 5139 +0.232, NGC 6553 +0.243,
  NGC 6656 +0.189).

**Reading.** In field-dominated outer bins the mixture reads the outer cluster dispersion high. The likely cause is that
the real field is not one Gaussian in proper motion, and its wings near the cluster mean are taken up by the cluster
component. The real fit uses the same pipeline on the same kind of field, so it most likely carries a similar upward
offset in the same six clusters. If that holds, the pipeline turns a flat (Newton) truth into a slope of about +0.9,
and the measured b of -0.18 sits about 1 sigma_b below what the pipeline makes from Newton. Nothing here is graded:
the offsets are measured on mocks, not on the clusters, and correcting the data with them would be a post hoc fit.

V5 (s_int fixed at 0, GFC1's error model): b +0.57 +- 0.41 / +0.47 +- 0.35, chi2 157 / 20. Read with the twins: that
slope sits where the pipeline's own Newton offset puts it.

## Variants (information, from `gfc2_results.out`)

V1 Plummer reference on the GFC2 membership: b +0.08 +- 1.19 / +0.06 +- 1.01. V2 King at the median r_t / rh_l:
-0.18 +- 1.18 / -0.16 +- 0.99. V3 radial: -0.13 +- 1.46 / -0.12 +- 1.23; tangential: -0.52 +- 1.14 / -0.45 +- 0.96.
V4 y against ln(g_ext / a0): -0.011 +- 0.050 (-0.2 sigma; form B REST expects a negative slope). All UNDECIDED.

## Reading for the record

GFC2 fixes GFC1's membership failure (every cluster now sits at its catalogue central dispersion, and the label-swap
guard passes) and returns UNDECIDED on both footings, as its forecast expected. The outer-dispersion excess does not
measurably follow the Galactic field. Neither form B REST (slope 1) nor Newton = LCDM = form B MOVE (slope 0) is
separated, because the scatter between clusters stays at 0.08 in ln Q. The post hoc twins point to the measurement
itself as the main source of that scatter: a cluster-dependent upward offset in field-dominated cones, of the same
size as the scatter. A version that could separate REST from Newton needs a field model that is not one Gaussian
(e.g. a two- or three-component field, or a field built empirically from an off-cluster annulus), checked on the twins
to null within 0.02 in every cluster before any data run, or a sample that excludes field-dominated outer bins
(outer cluster fraction above about 0.3), frozen before it is read.

## Files

`gfc2_run.py` / `gfc2_results.out` / `.json` (frozen); `DEPARTURES.md`; `gfc2_twin_noise_info.py` / `.out` and
`gfc2_field_hole_info.py` / `.out` (information, post hoc).
