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

**D7. The neighbour counts behind the gate's a1 term (found in the record while writing the information rows,
before any ESD).** The gate's model (FBR1 A2) maps SLS1's `sls1_nb.npz` excess counts onto W10's mass bins. HFG1's
KA-recount shows those counts are the host-free (HF230) lenses' counts, not W10's; ISO1 recounted around W10
(`iso1_nb_iso.npz`) and found the gate's 0.5-1.1 Mpc gap larger (+0.185 / +0.181 dex on B21's data). The ledger's
C5 is therefore partly EXTERNAL to the sample. RAW11's frozen sweep keeps the gate's model (SLS1's counts); the
W10-recount model is graded on our CENTRAL-D data as an information row in `raw11_info.py`, beside the isolation
rows f20, f30 and HF230 (each with its own counts and model). It sets no word.

## From the independent Opus review (before any ESD, grade or word)

The review read the scripts against these criteria while the stage and the model stage ran. Its findings and what
was done:

**R1 (model bug, fixed; D-model).** The gas / hot-gas sweep rebuilt log M_gal before KRR1's bin loop, so the weights
`wgM` that pick SLS1's count groups for each bin were recomputed from the swept masses: every gas != 1 or f_hot = 1
cell got different neighbour COUNTS, not only remapped neighbour masses. Fixed: `wgM` stays keyed to the record's
masses (`lmG0`); the histograms, medians, host and r_ta follow the swept masses. The model stage was killed and
rerun from the start (CENTRAL cells and K-model were unaffected).

**R2 (fixed).** Worker 0 of each stage never wrote a checkpoint (its index skip jumped over the multiples of
60,000). Fixed in the code; the DR4.1 workers and Legacy worker 0 were already running with the old code and are
not restarted (a checkpoint changes no sum).

**R3 (operational).** Legacy worker 1 starts only after the DR4.1 workers finish (memory).

**D8 (R4).** The randoms' north / south split follows the footprint fill (about 46 / 54), not the lenses' (50 /
50). The grade reweights the randoms per (mass bin, hemisphere) to the lenses' split before the boost and the random
term. It changes a near-constant factor per bin (absorbed in GRADE-S; it enters GRADE-A and G11c).

**D9 (R7).** A single injected realisation passes the five 2-sigma group tests and the chi^2 line only about 80 %
of the time, so K-plant as frozen could print NO VERDICT by chance. K-plant now reads as HFG1 / KLG1's calibration
twin: 400 draws of the noise-free injected profile plus Gaussian noise from the plant's own jackknife covariance
(seed 20261209 + footing) pass GRADE-S in >= 70 %; K-mutant: the same draws with the gap planted fail in >= 90 %.
The single injected realisation is printed beside each.

**D10 (R5).** Added: B21 / our level on the inner points per bin (kappa_b, information); Legacy GRADE-A and G11c
printed; the table's change in sigma. The isolation rows are in `raw11_info.py` (D7).

**Limit (R6).** The true-geometry query uses a 1.0001 radius margin while the flat-sky offset can exceed the true
angle by up to about 0.3 % at Dec -35, z 0.1: a sliver of sources in the 2.2-3 Mpc bin of the lowest-z southern
lenses is missed. Kept as is so that every worker uses the same code; stated as a limit (the randoms carry the same
geometry).
