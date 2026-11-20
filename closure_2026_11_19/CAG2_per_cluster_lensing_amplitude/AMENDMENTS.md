# CAG2 amendments (each logged before the result it affects)

## A1 (2026-11-19, after extraction, before any model number): CLASH name alias
Donahue et al. 2014 list "MACS1532+30"; Umetsu et al. 2016 list the same cluster as "RXJ1532.9+3021" (RX J1532.9+3021 = MACS J1532.8+3021,
z 0.36). The extractor's name key missed the match. Alias MACS1532 -> RXJ1532 added. This is a name identity, not a selection.
Clusters in the Chandra table without an Umetsu 2016 lensing fit (A1423, MACS1311, MACS1423, MACS2129, CLJ1226) are out because they have
no lensing mass in the frozen source, as frozen.

## A2 (2026-11-19, before any model number): XXL trends by halves
Many HSC-XXL clusters have lensing S/N below 1 (some posterior M200 errors exceed the value), so a per-cluster log ratio is not defined
for them. For S4 only, the mass and redshift trends are read as the difference of the sample statistic L_S (sum ratio) between the
halves split at the median gas mass and at the median z (bootstrap sigma), instead of a slope of L_i. S4's per-cluster rms is not reported.
The primary S4 statistic (sum ratio) is unchanged.

## A3 (2026-11-19, POST HOC, after the central run; changes no word): two diagnostics
The central run reads form B consistent with the lensing masses on S1-S3 (sum ratio near 0), far from ESH1's +0.24. Two reported-only
diagnostics are added, decided now, before computing them:
- **D1 gas-source swap.** Cross-match LoCuSS (S1) and CCCP (S2) clusters to the eRASS1 primary catalogue v3.2 (the record's
  `real_research/data/erass1cl_primary_v3.2.fits`, within 3 arcmin and |dz| < 0.02). For the matches, (a) the ratio of the deep
  pointed gas mass to the eRASS1 catalogue MGAS500 moved to the same radius r500,WL with the record's own gas shape, and (b) form B's
  L_S on the same clusters with the eRASS1 catalogue gas (x 10^0.005, the record's eRASS1 offset, as in ESH1) in place of the deep gas.
  This tests whether ESH1's gap is in the gas input rather than in the law.
- **D2 same-rules trends for LCDM's baryon test.** The trend statistics of the frozen trend section are computed also for the LCDM
  baryon test, so the S3 / S4 mass trends can be read for both models.

## A4 (2026-11-19, POST HOC, before computing it; changes no word): ESH1's own clusters through this lane's aperture method
ESH1's 62 gas-bearing eRASS1 x HSC clusters carry per-cluster NFW lensing masses (Okabe et al. 2025, M500WL) and the catalogue MGAS500.
They are put through the same per-cluster statistic (sum ratio at r500,WL; gas moved from the catalogue R500 to r500,WL with the record's
shape; x 10^0.005 as in ESH1), for form B and LCDM's baryon test. Purpose: check that the aperture method sees ESH1's gap on ESH1's
clusters, so the difference from S1-S3 is a sample property, not a method property. Reported only.
