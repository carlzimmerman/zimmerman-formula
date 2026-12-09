# RAW11 departures from FROZEN_CRITERIA.md

Each is written when found. D1-D5 were found while writing and testing the code, before the stage produced any sum
and before any ESD, grade or word of this lane existed.

**D1. Graded points: 48, not 44.** The criteria copied KRR1's text ("11 radii x 4 bins = 44"), but B21's file has
12 radii at R >= 0.08 Mpc and KRR1's own code and output grade 48 points ("graded points 48"; FBR1 prints "/48").
The harness is the authority: GRADE-S has 48 points and 44 degrees of freedom (48 - 4 levels), GRADE-A 48.

**D2. True angular geometry for every graded variant.** KSY1's estimator queries sources with a flat metric in
(RA, Dec) radians: no cos(Dec), no RA wrap. In the south (Dec -26 to -36) the RA half-width of the query is
cos(Dec) times too short, so annuli beyond about R cos(Dec) (2.4-2.7 Mpc of 3) are truncated, and lenses near RA 0
lose the sources across the wrap. The stage now queries a unit-vector tree with true angles and wraps RA for every
graded variant. KSY1's geometry is kept verbatim in one extra variant (A, 0.2, point, "ksy1"), which carries
K-repro and appears as a one-at-a-time row ("KSY1 query geometry") in the per-assumption table.

**D3. A second GRADE-S covariance, information only.** The frozen GRADE-S divides the covariance by lambda_b
lambda_b' and so ignores the uncertainty of the fitted level. The grade also prints a form in which lambda is
refitted in every jackknife replicate and the covariance is taken from the normalised replicates. The word is set by
the frozen form; the D3 form is printed beside it and does not enter FRAGILE.

**D4. K-plant-exact tolerance.** The gate's model changes sign beyond 1.4 Mpc in the lowest mass bin (neighbour
deficit), so a pure relative tolerance is undefined there. The check reads |injected - model| <= 3 % of |model| or
0.05 Msun/pc^2, whichever is larger. For the same reason the planted profile is interpolated linearly in log R, not
log-log.

**D5. No second lens photo-z in hand; a bias sweep instead.** The stage's match of the W10 lenses to
`KiDS_DR4_brightsample_LePhare.fits` found every lens (181,477 within 0.5 arcsec) with LePhare's REDSHIFT equal to
ANNz2 (median |difference| 0.0000): LePhare was run at the ANNz2 redshift, so it is not a second photo-z. The lens
redshift axis becomes a bias sweep, z_l -> z_l +- 0.01 (1 + z_l) (P / M), a generous bracket on the bright sample's
ANNz2 mean bias. To keep the run inside budget the P / M sets are staged at (dz 0.2, point, no additive term) only.
Data cells: 48 (ANNz2: dz x Sigma_crit x additive x randoms x boost) + 8 (P, M x randoms x boost) = 56 per
catalogue. Independent lens photo-z (own SED fits) is not computed: stated as a limit.

**D6. Workers.** Each catalogue is staged by two worker processes (positions split by index modulo 2) and summed
by `raw11_merge.py`, which runs K-repro and the counts. Sums are additive, so the split changes no number.
