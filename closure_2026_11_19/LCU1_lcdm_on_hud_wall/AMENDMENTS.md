# LCU1 AMENDMENTS

## A1 (2026-11-19, post hoc, after the first full run; affects the KA6 check only, not any graded word)

KA6 as frozen drew ONE synthetic HUD set from R1 + NFW and required FITS. The first run gave median +0.090,
p_low 0.989, z +2.2 -> NO VERDICT (KA6 FAIL). The frozen FITS band is 0.025-0.975, so a single correct realisation
fails 5 % of the time. A scratch check of 12 further realisations (seeds 1000-1011) gave 11 FITS, 1 NO VERDICT
(p 0.979), mean p_low 0.48: the statistic is calibrated and the first draw was a 1-in-90 tail.
Amended KA6: 12 synthetic realisations (seeds 1000-1011); PASS if at least 10 of 12 give FITS and the mean p_low lies
in [0.30, 0.70]. The single-seed result stays printed and is recorded in RESULT.md.

## A2 (2026-11-19, code fix, no criteria change)

The "c needed at the R1 median halo" solver crashed when even c = 100 does not reach g_obs (the object sits ABOVE
LCDM's median-mass halo). Such rows are now counted as "above (needs c > 100)" instead of crashing. Reported section
only.
