# XGP1 amendments

## A1 (2026-11-19, POST HOC: after the first full run, before this RESULT was written)
The first run (kept as `xgp1_run0_before_A1.out` and `xgp1_results_run0_before_A1.json`) had three code faults. They are fixed below and the
lane is re-run. No word rule, cause list, bracket or check bound changes. Both runs are reported in RESULT.md.
1. **a3 units.** The eRASS1 MGAS500 (1e11 M_sun) was converted to 1e13 M_sun, but the XXL Mgas500 it was compared with is in 1e14 M_sun.
   That put the eRASS1 points 1 dex high (first run printed +1.369). Fix: compare both in 1e14 M_sun. a3 is descriptive and never counted.
2. **c2 aperture.** The frozen c2 names Umetsu's bias-corrected, weak-lensing-calibrated M500,MT. The first run placed that mass at Eckert's
   r500,MT, and also printed a variant that used Eckert's own M500,MT (from r500,MT). Those are two different mass scales: Eckert's M500,MT
   is a median 1.87 times Umetsu's column (40 clusters), because Eckert 2016 took the earlier M-T relation. A mass taken from its own r500
   is self-consistent only at that radius. Fix: c2 uses Umetsu's M500,MT at its own r500 (rho_crit, Om 0.28). Eckert's M500,MT at
   r500,MT is reported as a labelled extra. D_scal uses Umetsu's column.
3. **Bootstrap of the matched XXL sample (e1 and the joint run).** The first run resampled only the eRASS1 groups. The same 42 XXL clusters
   are reused about 4.4 times each, so XXL's own sampling noise was missing (sigma 0.014 for 186 picks of 42 clusters). Fix: a two-level
   bootstrap. Each draw resamples the eRASS1 clusters, giving the pick counts w_j, and multiplies each XXL cluster by an independent
   Poisson(1) multiplicity. sigma_R is recomputed with this.

## A2 (2026-11-19, POST HOC, descriptive only; changes no number in the sum and no word)
After a3 (fixed) read +0.369 dex, i.e. eRASS1 gas HIGHER than XXL at fixed T, a one-off look checked its sub-ranges: T 1-6 keV +0.418
(357 clusters), T 2-5 keV +0.447 (79). The eRASS1 clusters with KT errors under 30 % sit at median z 0.09, against XXL's 0.33. a3 cannot
separate eROSITA vs XMM temperature calibration, flux selection at fixed T, evolution and aperture, so it stays uncounted. It is
reported as pointing the opposite way to "the eRASS1 gas is low".

## A3 (2026-11-19, POST HOC, reported only; changes no word)
f2 as frozen takes K18 stars on XXL at Eckert's M500,MT. A1.2 showed that mass is 1.87 times Umetsu's HSC-calibrated M500,MT. A variant
puts K18 at Umetsu's M500,MT for XXL, and also does so in the joint run. It is reported next to the frozen f2 and does not replace it.
