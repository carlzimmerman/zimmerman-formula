# RDU1 FROZEN CRITERIA (2026-11-19): what predicts the HI-rich UDG residual?

TEST lane, not blind. Adopts nothing, relabels nothing, no scorecard change. kappa = 1/2 FITTED; not theory closed.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled (canonical a0 9.3603e-11,
alt 1.1312e-10); a word holds only if both footings give it.

Frozen before any correlation with the residual was computed. Before freezing, only covariate coverage was looked at
(counts and ranges of M_b, r_e, a100 / Durbala matches; no residual). Amendments go in AMENDMENTS.md before the result
they affect.

## Rows and residual

- H: the 105 HUD rows of UDP1 (class "R2 ALFALFA HUDs", Leisman+2017 minus the FRIDA objects). Delta_H = UDP1's form B
  residual (point mass at 3 r_h, dex in g) plus HIW1's central per-row shift (hiw1_table.csv, D_B_can_central -
  D_B_can_udp1), applied to both footings exactly as CDT1 does. Secondary (sensitivity only): UDP1's fixed i = 60 value.
- S: UDP1's SPARC control rows (class "R5 SPARC control": Q < 3, i >= 30, mean over the last three points) with
  log M_b inside [min_H - 0.3, max_H + 0.3]. Delta_S = the same mean form B residual (dex in g).
- Computed by executing UDP1's code up to its main block (as CDT1 does; nothing written into UDP1 or CDT1).

## Observables (per row; NaN where not public)

Physical: P1 log M_b (control variable); P2 log Sigma_b = log M_b / (2 pi r_e^2) [r_e: HUD optical r_h (Leisman, g),
SPARC Reff (3.6 um)]; P3 size residual dlog r_e at fixed M_b (line log r_e vs log M_b fitted on S only, frozen as fitted);
P4 gas fraction M_gas / M_b; P5 log Sigma_* = M_* / (2 pi r_e^2); P6 colour (HUD g-r from Leisman; g-i from Durbala+2020
where matched, both samples); P7 log R / r_M at the residual's radius.
Measurement: M1 log SNR (a100 peak S/N); M2 W50 / W20 (a100 profile shape); M3 e_W50 / W50; M4 SDSS b/a (Durbala);
M5 log D; M6 distance method (H: a100 flow-model zone cz < 6000 km/s vs pure Hubble >= 6000; S: SPARC f_D 1 Hubble
flow vs 2-5 redshift-independent); M7 beam/size = ALFALFA 3.5 arcmin at D / (2 r_e); M8 Leisman Set (R vs B);
M9 environment N_nb = a100 sources within 1 Mpc projected and |dcz| < 500 km/s (rows with a position only);
M10 log W50 (mechanically coupled, see below). HI line asymmetry: not public for a100 (not available; stated, not
substituted). NUV-r: not on disk; not downloaded (g-r / g-i used).
Mechanically coupled (reported, never graded as drivers): M10 log W50 (Delta ~ +2 log V) and P1 log M_b (Delta ~ -0.5
log M_b in the deep regime); M5 log D enters through M_b, so it is graded only as a partial correlation at fixed log M_b.

## Statistics

(a) Within H, per footing, each observable x except M10 / P1: Spearman rho(Delta, x) and the partial Spearman at fixed
log M_b (ranks of Delta and x each residualised linearly on rank of log M_b, Pearson of residuals). 95 % CI from 2000
bootstrap resamples; p from 5000 permutations. Multiple-test correction: Benjamini-Hochberg at q = 0.05 over the graded
family (P2-P7, M1-M9 that have >= 20 finite rows). A DRIVER: BH-significant partial correlation with |rho_partial| >= 0.25,
in both footings. Effect size: OLS Delta = a + b x + c log M_b on H; shift = prediction at x_ref minus the H median,
x_ref = S median of x if x exists for S, else the H 90th percentile in the direction that raises Delta. A driver
"explains the gap" if shift >= +0.32 dex (half the -0.64 gap). Joint within-H OLS of all graded observables with complete
rows (standardised), bootstrap CI, reported.
(b) Across H + S, per footing: OLS M0 Delta = c0 + c_H I_H; M1 adds the physical block {log M_b, P3 size residual, P4 gas
fraction, P7 log R / r_M}; M2 adds P2 log Sigma_b instead of P3 (they are redundant at fixed M_b). Bootstrap 2000 (rows
resampled within sample). Matched subset: each H row's nearest S row in the standardised physical block (log M_b, P3,
P4); median of the pair differences with bootstrap CI. Within S alone: OLS Delta on the physical block, then predict
Delta at each H row's covariates; "S predicts" = median of those predictions minus S median.
Support guard: fewer than 8 S rows inside the H 10-90 percentile box of (P3, P4) -> NO VERDICT (COLLINEAR).
(c) Method swap on SPARC: S rows with an a100 W50 (UGC number = AGC number): Delta_width - Delta_resolved =
mean over the last three points of 2 log10(V_w / V_obs), V_w = W50 / (2 sin i_SPARC) (primary); also i = 60 and i from
Durbala b/a (q0 0.2) (secondary). Power floor 8 rows. Within S: Mann-Whitney of Delta for f_D = 1 vs f_D 2-5.

## Decision lines (both footings must agree; otherwise NO VERDICT (FOOTING))

- PHYSICAL: in M1 (or M2) |c_H| <= 0.20 with the 95 % CI containing 0, AND the S-only fit predicts a HUD-minus-S shift
  <= -0.32 (the physical slope exists in S itself, not only across the samples).
- OBSERVATIONAL: in M1 c_H <= -0.30 with CI excluding 0 (membership still matters), AND either a measurement observable
  (M1-M9) is a within-H DRIVER that explains the gap, or the method swap gives a median <= -0.30 with CI excluding 0.
- NO VERDICT otherwise, with the reason named: MEMBERSHIP-ONLY (c_H <= -0.30, CI excludes 0, no physical or measurement
  observable explains it), COLLINEAR (support guard), or POWER.

## Hand estimate (written before the run)

Gap -0.64. S size residuals span about +-0.2 dex and HUDs sit about +0.15 above the S line; to give -0.64 from size alone
needs a slope near -4 dex per dex, which would spread S by about 0.8 dex (S scatter is about 0.15): not seen, so size
cannot carry it. Gas fraction: HUD about 0.85 vs S about 0.6; needs about -2.5 per unit, would spread S by over 1 dex.
Expected: c_H stays near -0.6 after the physical block, S-only predicts less than -0.1, within-H correlations weak
(|rho| < 0.3) apart from the coupled W50 / M_b; method swap near 0 (+-0.1) for normal dwarfs. Expected word: NO VERDICT
(MEMBERSHIP-ONLY).

## Checks

- KA1 (known answer): CDT1's matched-control diagnostic reproduced: HUD median -0.637 / -0.676, matched SPARC +0.005 /
  -0.032 (canonical / alt), each to 0.005.
- KA2: per-row Delta_H equals UDP1 D_B (+ HIW1 shift) to 1e-3.
- MUTATE (shuffle Delta, 20 seeds, within H for (a), within the pooled table for (b)): must kill correlations: median
  |rho_partial| < 0.10 per observable, BH drivers in <= 10 % of shuffles, M0 |c_H| < 0.10 (median over shuffles).
  A failure voids the run.
