# CLD frozen criteria: ten doors into the cluster discrepancy, one agent each, combined at the end by a rule fixed here

2026-12-21. Committed alone, before any lane runs. Tool `cld_joint.py` and its unchanged output are committed with it (it returns JCF1's 22.30 / 20.42 and the rival's 28.15 / 26.10).

**Not blind.** Every row's present reading is known (JCF1, LSC1, CFF1, MIC1, GDC1). Expected directions are written per lane, so a result in the expected direction carries less weight.
kappa = 1/2, 5.41 and L* FITTED. Footings printed side by side, never pooled. Cold dark energy, never a particle. Information only: no lane adopts anything or moves a gate word.

## The problem
Form B gives a cluster 5.41 times the baryons it still holds. Pointed clusters agree (-0.02 to -0.05 dex). Clusters found by eROSITA and weighed by survey lensing read high: HSC +0.14 / +0.12, KiDS outer +0.09 to +0.18, eFEDS +0.27 and
+0.39; XXL, also weighed with HSC, does not (-0.03). With every input error counted the 17 rows are consistent (p 0.17 / 0.25), weakly.

## Common rules
1. Work only in your own folder `CLDnn_*/`. No git commands that write, no push, no downloads. Published pages may be read, two at most; name any file you need but may not fetch (source, size) in RESULT.md.
2. Before any graded number: write `PLAN.md` with every choice left open here, its UTC time and sha256 in `PLAN_SHA256.txt`. Later changes go to `DEPARTURES.md`, each marked before or after its number was seen.
3. Every lane has: a known-answer check against a stored or published number; a mutation that must bite; the headline number by a second route; the same rule applied to standard cosmology.
4. A fail is checked as hard as a pass. If the test lacks power, the word is NO POWER.
5. Rows are named as in `cld_joint.py`. A lane that changes a row writes `shifts.json` for the tool: the change of log10(data / prediction), its own extra error, both h, both models. It must hold every change the lane supports, helpful or not.
6. One process, one thread, runs of about a minute, under 4 GB of memory and 200 MB of files (scratch outside the repository). The machine is shared and busy.
7. RESULT.md: at most 70 lines, verdict first, plain words, numbers with errors, what would change it. No home paths, no addresses, no chat quotes.

## Lanes, tests and words
**CLD01 rule 5 as written.** Rule 5 gives a hot system 5.41 times the baryons that FELL IN; the cluster path uses what it still HOLDS (GLC2, derivation step 3). Graded as written, the amount lost is not predicted. What is left to test?
T1 floor: gas can leave, the cold share cannot, so no sample may lie below the "holds" prediction. HOLDS if no row is below -2 with every error and the joint one-sided test has p >= 0.05 (simulated from JCF1's covariance, each sample free upward).
T2 shape: one free amplitude >= 1 per cluster bin; do inner and outer bands of the same clusters agree in the collisionless layout (CFF1 addendum's "halo of a richer cluster"; the scaled layout printed)? HOLDS if p >= 0.05 on KiDS-Legacy (calibrated) and on HSC.
T3 budget: the amounts needed against what the patch holds, and the energy to lift the lost gas against what black holes supply. Printed. T4: what this reading predicts that standard cosmology does not; if nothing, say so.
Words: RULE HOLDS, AMOUNT NOT PREDICTED / FLOOR BROKEN / SHAPE BROKEN / NO POWER. Expected: the first.
**CLD02 one published loss curve for both models.** JCF1 gave standard cosmology a fixed 10 % loss; real light clusters lose more. Retained fraction d(M500) from pointed hydrostatic gas fractions on disk (no lensing masses) plus SBC1's stars, fixed in PLAN.md;
second curve: one published simulation. Solve M500 = M_b(<R500) / (d(M500) x 0.157) per cluster, grade all 17 rows for rule 5 as written and for standard cosmology. Words, per model: JCF1's CONSISTENT / TENSION / INCONSISTENT, and LOSS CURVE HELPS (chi-square
falls by >= 4 at both h) / HURTS (rises by >= 4) / NO CHANGE. Expected: eFEDS and HSC improve, XXL and pointed rows worsen (JCF1's mass trend is 0.00 +- 0.06 where such a curve asks for about 0.15).
**CLD03 eFEDS against XXL.** Both weighed with HSC, same baryon mass, 0.31 +- 0.08 dex apart. Build both the same way from the per-cluster tables (gas, lensing mass, redshift, one radius convention, matched in baryon mass and redshift), then change one cause at a time:
mass statistic, aperture, gas instrument at fixed luminosity, selection with scatter, redshift, stars. Words: RECONCILED (|difference| <= 0.10 and <= 2 sigma) / REAL CONFLICT (>= 0.15 and >= 3 sigma) / PARTLY. Shifts for the eFEDS and XXL rows on the common footing. Expected: part of it is
the mass statistic, which raises XXL.
**CLD04 neighbouring matter.** Standard cosmology's rows include matter in neighbouring structures (bias x linear correlation); form B's never did, though its large-scale matter is the same. Primary: the rival's own function, at form B's own mass. Bracket: only where the
profile's density is below the linear expectation (DR6). All HSC and KiDS rows, all 15 KiDS keys and the gate card's cell. Words: MATTERS (chi-square falls by >= 4, or a row crosses 2) / SMALL / BREAKS A KEY. Expected: helps by 0.01 to 0.045 dex in the outer rows.
**CLD05 galaxy motions, no lensing.** Weigh eRASS1 clusters (z 0.03 to 0.25) by the velocities of their galaxies (DESI DR1 group table, SDSS redshifts, on disk). Stack in bins of form B's predicted mass; measured against predicted dispersion (Evrard et al. 2008 relation, velocity bias 1.00 +- 0.05).
Known answer: pointed clusters or mocks. Level at lg M_b 13.7: SIDES WITH HSC (>= +0.10 and 0 excluded at 2 sigma) / SIDES WITH KIDS AND POINTED (|level| <= 0.07 and +0.14 excluded at 2 sigma) / UNDECIDED. Trend with mass: LIGHT CLUSTERS HEAVIER THAN FORM B (>= 0.10 per dex at 3 sigma) / NO TREND (|b| < 0.10, error <= 0.04) / UNDECIDED.
No expectation.
**CLD06 which shear scale.** DES, KiDS and HSC on eRASS1 clusters, from the calibration papers' sources on disk (2402.08455, 2402.08456, 2503.09952), HSC's own redshift shifts (dz3 0.115, dz4 0.192), and same-lens galaxy comparisons (arXiv 2506.21677 v2: KiDS low at lens z 0.2 to 0.4, HSC's bin 4 high; no ratio printed). Also a DES row: DES-calibrated masses against form B on the whole
catalogue. Words: HSC HIGH / KIDS LOW / BOTH / UNDECIDED (line 0.03 dex at 2 sigma against the weighted mean). Output: centres and sizes for the tool. Expected: mixed; KIDS LOW would hurt form B.
**CLD07 gas in light clusters.** eROSITA's gas scale is checked on bright clusters only. Test it at low mass: gas mass against sqrt(L500 x R500^3 / emissivity) per instrument (eRASS1, eFEDS, XXL, GS4's pointed sets), and direct matches. Words: SCALE HOLDS (light minus heavy within 0.03, error <= 0.03) / LIGHT CLUSTERS' GAS IS LOW or HIGH
(>= 0.05 at 2 sigma) / NO POWER. Output: gas centre and size per eROSITA row. Expected: none; JCF1 leans on eRASS1 gas 0.06 dex too low.
**CLD08 stars.** (a) Count the stars in eRASS1 clusters directly from the DESI group table and compare with SBC1's shares. (b) The star mass scale: published measurements for red cluster galaxies and what the framework's own elliptical rows ask (EIM1, SQM1). (c) Light between galaxies. Words: STARS UNDERCOUNTED (>= 0.05 dex at 2 sigma) / HOLDS / OVERCOUNTED / NO POWER.
Shifts for all 17 rows, pointed rows included. Expected: heavier stars help survey rows by 0.02 to 0.05 dex and strain pointed rows by 0.01 to 0.02.
**CLD09 KiDS weighs eFEDS's clusters.** eFEDS's lensing is HSC's alone. KiDS-Legacy covers part of the field. Measure KiDS shear around the same eFEDS clusters (LSC1's calibration, the record's stack with randoms), against HSC-calibrated masses (Chiu et al. 2022, table C1) and against form B from measured gas (Bahar et al. 2022). Words: KIDS CONFIRMS HSC (|lg KiDS/HSC| <= 0.10 and -0.21
excluded at 2 sigma) / KIDS READS LOWER (<= -0.10 at 2 sigma) / KIDS READS HIGHER / NO POWER. Expected: none; confirmation hurts form B.
**CLD10 blind recheck of JCF1 and LSC1.** Rebuild the joint test from source tables without opening JCF1's or LSC1's RESULT.md, .out or .json before your own number is written. Look for double-counted or missing errors and covariances, and for agreement bought by wide errors. Words: CONFIRMED (chi-square within 3 of JCF1's, same word) / CONFIRMED WITH CORRECTIONS / REFUTED. Then: which single change of one input would
bring every row inside 2 on its own lensing error?

## Combination, fixed now
- The lead re-runs every lane's main script and checks before using it. A lane whose known answer fails or whose mutation does not bite does not enter.
- **All supported corrections of data or prediction (CLD03, 04, 06, 07, 08, 09) enter one joint run together, helpful or not,** for both models. CLD05 enters as an extra row with its own error if it has a word. CLD01 and CLD02 change how the rule is read and are printed apart; using them is Carl's decision.
- Reported: chi-square, p and JCF1's words; the largest score on lensing error alone; how much rests on each lane (each left out in turn). A better fit is called better only if chi-square falls by >= 4 and no single lane carries it.
- What may be said: at most "consistent", never "solved", unless every row passes on its own error with inputs fixed before the row was seen.
