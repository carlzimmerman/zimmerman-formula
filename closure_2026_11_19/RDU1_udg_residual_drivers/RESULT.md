# RDU1 RESULT (2026-11-19): what predicts the HI-rich UDG residual? Frozen word OBSERVATIONAL, VOID by the frozen MUTATE line; in substance NO VERDICT (MEMBERSHIP-ONLY): no observed physical or measurement variable carries the -0.62 dex gap

TEST lane, not blind. Criteria FROZEN_CRITERIA.md (sha256 7bd21d27..., CRITERIA_SHA256.txt, 20:14 EST) before any
correlation; AMENDMENTS.md A1 (bug fix), A2 and A3 (post hoc, labelled). Adopts nothing, relabels nothing, no scorecard
change. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings never pooled; every number below is canonical, alt within 0.01 relative to S (rdu1.out has both).

## Verdict

- **Frozen word: OBSERVATIONAL on both footings, but the run is VOID by the frozen MUTATE line** (A3). The shuffle failed
  the "median |rho| < 0.10" line only on Durbala g-i (n 27, whose null median |rho| is 0.13); every n = 105 observable
  passed (max 0.092), as did the BH-driver rate (0.05 / 0.10) and c_H (0.05 / 0.03).
- The frozen OBSERVATIONAL rests on one item: log D at fixed log M_b (partial rho -0.32, BH-significant), extrapolated
  to SPARC's median distance (~10 Mpc, about 1 dex outside the HUD range of 29-120 Mpc), which gives +1.5 dex. Post
  hoc (A2) this is a suppressor artefact. The raw rho(Delta, log D) is +0.005, and HUD distance terciles minus SPARC at
  the same M_b give -0.66 / -0.58 / -0.63. Distance does not drive the gap.
- **In substance: NO VERDICT (MEMBERSHIP-ONLY), which is the hand estimate.** The physical block moves the membership
  coefficient only from -0.618 to -0.552 [-0.650, -0.460]. SPARC's own physical slopes predict only -0.075 at HUD
  covariates. Measuring SPARC dwarfs by ALFALFA width reproduces their resolved residual (+0.013). The within-HUD
  correlates are W50 restated.

## Table (canonical; H = 105 HUDs, Delta with HIW1 central shift; S = 83 SPARC rows, log M_b 7.87-9.96)

(a) Within H, partial Spearman at fixed log M_b, BH q 0.05:

| observable | partial rho [95 %] | p | BH | effect to x_ref (dex) |
|---|---|---|---|---|
| P2 log Sigma_b | +0.17 [-0.01, +0.35] | 0.07 | | +0.09 |
| P3 size at fixed M_b | -0.17 [-0.34, +0.02] | 0.08 | | +0.09 |
| P4 gas fraction | +0.15 | 0.13 | | -0.08 |
| P5 log Sigma_* / P6 g-r / P6b g-i (n 27) | +0.07 / +0.01 / +0.06 | > 0.49 | | <= +0.13 |
| P7 log R/r_M | -0.17 | 0.07 | | +0.09 |
| M1 log SNR | -0.24 [-0.42, -0.05] | 0.015 | yes | -0.89 (better S/N is LOWER) |
| **M2 W50/W20** | **+0.60 [+0.45, +0.73]** | 2e-4 | DRIVER | +0.29 (< 0.32) |
| M3 e_W50/W50 | -0.32 | 0.001 | DRIVER | +0.14 |
| M4 SDSS b/a | -0.11 | 0.25 | | +0.03 |
| **M5 log D (partial)** | **-0.32 [-0.50, -0.13]** | 0.001 | DRIVER | **+1.50 (extrapolated)**; +0.26 clamped to H range (A2) |
| M6 flow zone vs Hubble | -0.32 | 0.001 | DRIVER | -0.12 |
| M7 beam/size, M8 Set R, M9 a100 neighbours | +0.03 / -0.20 / +0.09 | > 0.04 | | <= +0.26 |
| coupled (not graded): log W50 | rho +0.90 | | | |

(b) Across H + S: M0 c_H -0.618 [-0.693, -0.547]. M1 (+ log M_b, size residual, f_gas, R/r_M) c_H -0.552
[-0.650, -0.460], size coefficient -0.33 per dex. M2 (Sigma_b instead of size) c_H -0.552. The S-only fit predicts
H minus S = -0.075 [-0.121, -0.023]. The nearest-match on (M_b, size, f_gas) gives a median difference of -0.648
[-0.701, -0.546] (15 distinct S rows, 0.5 sd away). Support guard: 13 S rows in the HUD box (passes).
(c) Method swap on 15 SPARC dwarfs with a100 W50: width minus resolved = +0.013 [-0.007, +0.091] at SPARC's own i;
i = 60 gives -0.07; i from Durbala b/a gives +0.01 (n 12); the full HUD pipeline (point mass at 3 r_e, i 60) gives
-0.07 [-0.28, +0.08]. SPARC Hubble-flow vs redshift-independent distances: -0.02 vs +0.02 (p 0.44).

## Reading

Every within-HUD measurement driver is W50 in another form. W20 - W50 is a constant 19 km/s inside H (Spearman with W50
+0.00), so W50/W20 tracks W50 (rho +0.64). Peak S/N and e_W50/W50 are flux/width ratios. With M_b held fixed, Delta is
roughly 2 log W50. The joint fit (n 105, R^2 0.77, post hoc) rebuilds W50 from S/N, D and M_b. The physical variables
point the right way inside SPARC: larger size at fixed M_b gives lower Delta (partial -0.35, p 0.003). But SPARC's
slope is about ten times too shallow to carry the HUDs, and HUDs matched in M_b, size and gas fraction stay 0.65 below.
The ALFALFA width route works on normal dwarfs. What is left separating H from S is the one thing the table cannot hold
per object: HUD inclinations are statistical, SPARC's are measured (and HUD rotation is never resolved). INC2 bounds
that at 0.07-0.19 dex.

## Checks

KA1: CDT1 matched diagnostic reproduced: HUD -0.637 / -0.676, SPARC +0.005 / -0.032 (to 4e-4, PASS).
KA2: per-row Delta equals UDP1 D_B to 5e-5 (PASS). MUTATE (shuffle, 20 seeds): FAIL on P6b only (see verdict, A3).

## Limits

- The HUD r_e is g-band (Leisman) while SPARC's Reff is 3.6 um, so size and Sigma carry a band offset.
- The HUD M_* uses a fixed g-r. Leisman's g-r errors are about 0.2 mag.
- HI line asymmetry is not public for a100 (not used). NUV-r was not fetched.
- Environment counts use the a100 HI catalogue as the tracer, and S has positions only for the 15 Durbala matches.
- The method swap uses UGC = AGC numbers (15 rows, W50 72-160 km/s), which is wider than HUD widths (most 30-80), so it
  does not test the narrow-line turbulence regime (HIW1 does).
- No resolved HUD curves are in the table.
- Not blind. No downloads (all inputs are the record's copies).

## Run

`python3 -I rdu1.py` (16 s, < 300 MB) -> rdu1.out, rdu1.json, rdu1_table.csv (188 rows);
`python3 -I rdu1.py --mutate` (3 s) -> rdu1_MUTATE.out; `python3 -I rdu1_posthoc.py` (0.4 s) -> rdu1_posthoc.out.
Logs: run_main.log, run_main_first_crash.log (A1), run_mutate.log.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
