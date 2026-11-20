# CAG2 frozen criteria: is form B's cluster lensing-amplitude gap general, cluster by cluster?

Written 2026-11-19 before any model-vs-data number was computed. What had been looked at before freezing: the table HEADERS and units
of the papers listed below (to fix apertures), and ESH1 / OCS1 / RT20 results. No cluster's gas mass was put through any model.
Not blind (ESH1's +0.24 dex is known). kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a
particle. Not theory closed. No scorecard row, no `project_apeiron`, nothing committed.

## Question
ESH1 found form B ~0.22-0.25 dex below eRASS1 x HSC stacked shear at 0.5-3 Mpc, with the record's catalogue gas (MGAS500).
Does the same gap appear cluster by cluster on independent samples that publish BOTH a lensing mass AND a measured X-ray gas mass in
a stated aperture? Does it depend on mass, redshift, dynamical state or radius?

## Samples (chosen now; extraction after this file is hashed)
| id | lensing mass | gas mass | aperture | extra |
|---|---|---|---|---|
| S1 LoCuSS | Mulroy et al. 2019 (arXiv 1901.11276) Table sample: M_WL = M500 from Okabe & Smith 2016 NFW fits | Mulroy 2019 Table obs: M_gas within r500,WL (Martino 2014 data) | sphere r500,WL (from M_WL, rho_crit(z), h 0.7, Om 0.3) | L_K,tot within r500,WL (measured stars) |
| S2 CCCP | Mahdavi et al. 2013 (arXiv 1210.3689) Table 2: M_WL at r500,WL | same table: M_Gas within r500,WL | sphere r500,WL as tabulated | dynamical state: D_BCG, K0 |
| S2p CCCP projected | Hoekstra et al. 2015 (arXiv 1502.01883) Table masses: M_proj(<0.5 Mpc), M_proj(<1.0 Mpc), cylinders | Mahdavi 2013 M_Gas at r500,WL (input to the gas profile) | cylinders R = 0.5, 1.0 Mpc (h70) | radius test |
| S3 CLASH | Umetsu et al. 2016 (arXiv 1507.04385) Table 2: M200c, c200c (NFW from SL+WL) -> M3D(< r) | Donahue et al. 2014 (arXiv 1405.7876) Chandra HSE table: M_gas(<r2500,X) = f_g,2500 x M2500 | sphere r2500,X (Chandra); radius bracket at r500,X with gas extrapolated by the record's own shape (reported, labelled model-dependent) | X-ray-selected (relaxed) vs high-magnification subsample |
| S4 XXL | Umetsu et al. 2020 HSC-XXL (VizieR J/ApJ/890/148/table2): M200c, c200c (NFW) -> M3D(< r500,MT) | Eckert et al. 2016 (arXiv 1512.03814) Table: M_gas,500 within r500,MT | sphere r500,MT (fixed by the M-T relation, not by the lensing) | stars: 1 % of M500,MT (Eckert 2016 HOD table) as the measured-stars bracket |
| WtG | NOT EVALUABLE: Applegate et al. 2016 and Mantz et al. 2016 sources hold no per-cluster lensing-mass table (lensing / X-ray ratios are figures only). Stated, not chased. |
| XMM-HSC / CHEX-MATE | not used (no public per-cluster table of both quantities in a source within the 50 MB budget). |

Cluster rules (frozen): keep a cluster when both masses are tabulated with a positive value; CLASH: drop rows flagged `*` (CLJ1226)
and rows with sigma(f_g,2500)/f_g,2500 > 0.5 (MACS0647, MACS2129); S2 split clusters (A115N/S, A223N/S...) are kept as tabulated.
XXL: cross-match by XLSSC number. Names across samples are not merged (a cluster in two samples is graded in each, independently).

## Models (the same input per cluster for all three)
1. **Form B** (the record's predictor, read only via OCS1's `ocs1_formb.py`, ESH1's `formb_full` body): input M_gas within the
   paper's gas radius R_g. The record's gas profile (beta 2/3, r_c = 0.15 R500, slope 2.777 outside) is normalised so that its mass
   within R_g equals the measured gas (for S1/S2/S4 R_g = R500 of the input, so this is the record's chain exactly; for S3 R_g = r2500,X
   and R500 = r500,X from the same Chandra table). Stars x (1 + f*), f* cells {0.034, 0.0615}; baryons + cold dark energy share
   (zn1_fn, "fs" mode, ZN4 shapes); turnaround truncation as in the record. No eRASS1 gas offset (+0.005) (it belongs to the eRASS1
   catalogue). Distances: published h70 masses converted with the record's q = DM(z,h)/(1+z)/DA_lcdm(z): gas x q^2.5, radii x q,
   lensing masses x q (M_lens scales as D). h cells {0.672, 0.686}. Footings: canonical and alt both run (expected identical in fs mode).
   Prediction: M3D(< r_ap) for spheres; M2D(< R) = pi R^2 (Sigma + Delta Sigma) for cylinders.
2. **Newton on baryons**: the same baryon profile (gas x (1 + f*)), no cold share.
3. **LCDM same-rules baryon test** (no lensing mass used to build it): M_LCDM(< r) = M_b(< r) / (Y_b Omega_b/Omega_m), with
   Omega_b/Omega_m = 0.157 (Planck 2018) and LCDM's own simulated baryon depletion Y_b = 0.90 at r500 (bracket 0.85-0.95) and
   0.85 at r2500 (bracket 0.75-0.95); M_b = gas + stars (f* cell). This is the universal-baryon-fraction check, written as a mass
   prediction so the same statistic and words apply. (Concentration-mass at the WL mass is circular and is not used.)

## Statistic and words (per sample, per model)
- Per cluster: L_i = log10(M_lens,i / M_pred,i) at the aperture; sigma_i from the lensing error (and gas error) in quadrature / ln 10.
- **Sample level (primary): L_S = log10(sum M_lens / sum M_pred)**, equal weights (noise-safe for low-S/N clusters; no weight that
  correlates with the lensing noise); sigma_L by bootstrap over clusters (2000 draws, seed 11). Z = L_S / sigma_L.
- Reported too: median L_i, inverse-variance mean of L_i, rms of L_i.
- Words (ESH1's rule, unchanged): sigma_L > 0.12 -> NO VERDICT (no power); |Z| <= 2 -> PASSES; Z > 2 and L >= 0.12 -> STILL FAILS;
  Z < -2 and L <= -0.12 -> FAILS LOW; otherwise NO VERDICT (over 2, offset < 0.12 dex). The word must agree over the four cells
  (f* x h) and both footings, else NO VERDICT (cells disagree).
- **FRAGILE** flag: any frozen bracket flips the word: (a) measured stars (S1: M/L_K = 0.8, from L_K,tot; S4: M* = 0.01 M500,MT;
  S2/S3: f* = 0.12 generic), (b) gas x 10^{+-0.04}, (c) Y_b bracket (LCDM only), (d) median L_i instead of L_S.

## The answer lines (frozen)
- **GAP GENERAL**: form B STILL FAILS on every sample with power (at least two samples with power), and the inverse-variance
  combination of the samples' L_S is >= +0.12 with Z > 3.
- **GAP NOT GENERAL**: form B PASSES on at least one sample with power whose L_S is below +0.08.
- **MIXED** otherwise.
- **SIZE**: combined L_S within +-0.10 dex of ESH1's +0.24 -> "same size as ESH1"; reported either way.
- Trends (per cluster, within each sample, form B L_i): slope of L_i against log10 M_gas (mass axis taken from gas, not the lensing
  mass, to avoid regression on the lensing noise), against z, and dynamical-state splits (S2: D_BCG < 0.02 r500,WL vs larger;
  K0 < 70 keV cm^2 vs larger; S3: X-ray-selected vs high-magnification). A trend is called when |slope or difference| / sigma > 3
  (bootstrap sigma); otherwise "no trend detected". Radius: S2 sphere r500 vs S2p cylinders 0.5 and 1.0 Mpc on the common clusters;
  S3 r2500 vs r500 (labelled model-dependent gas extrapolation).

## Hand estimate (before running)
At r500 a typical massive cluster has M_gas/M_WL ~ 0.12-0.13 (CCCP 0.12 +- 0.01). Form B's total inside r500 should be roughly the
baryons times a cold share a bit below the fair 6.4 (the share is spread to turnaround): about 5-6 x M_gas x (1 + f*), so
M_WL / M_formB ~ 7.8 / 5.5 -> L ~ +0.10 to +0.20 dex. Newton: L ~ +0.85 to +0.9. LCDM baryon test: M_b/(0.9 x 0.157) ~ 7.1-7.4 M_gas,
L ~ +0.03 to +0.05. Expect form B low on S1/S2 at a level near but perhaps below ESH1's.

## Known-answer checks (frozen)
- KA1 (published gas fraction): (i) XXL: recompute f_gas = M_gas,500 / (500 rho_c (4/3) pi r500,MT^3) from Eckert's own columns, median
  |ratio - 1| to their tabulated f_gas < 0.05; (ii) CCCP: sum-ratio M_Gas/M_WL from Table 2 within 0.02 of Mahdavi's f_gas = 0.12.
- KA2 (ESH1's level with this lane's wrapper): this lane's form B ΔΣ per cluster (same Mgas, R500, z, f* 0.034, h 0.672), stacked with
  equal weights on ESH1's H-A clusters and banded with ESH1's data weights, gives L_out (2-3 Mpc) within 0.015 dex of ESH1's stored
  equal-weight bracket (+0.144) [reduced shear omitted here, < 0.01 dex per ESH1].
- KA3 (projection): the record's projection on an NFW density reproduces the analytic NFW projected mass within 1 % at 0.5 and 1 Mpc.
- KA4 (aperture mass identity): this lane's M3D(< r) of form B equals the cumulative baryon + cold mass from the record's arrays.
- **MUTATE (must bite)**: gas masses (with their gas radii) shuffled across clusters within S1 and S2 (seed 7). The sample sum-ratio
  hardly moves by construction, so the bite is judged on the per-cluster scatter: rms(L_i) must rise by >= 0.05 dex in S1 and in S2.
  If it does not bite, the per-cluster reading is NOT EVALUABLE.

## Relation to earlier record work (to say in the result)
X-COP eta(R500) (hydrostatic masses, the old law kernel short by 1.7-2.1), XCV1 (caustic masses), CLS1 (no cluster state), ESH1 / OCS1 /
RT20 (stacked shear). None of these graded form B against per-cluster lensing masses with measured per-cluster gas.
