# RAW11 assumptions ledger: what G11a's frozen FAILS inherits, and from whom

Written 2026-12-09, before any script of this lane and before any number it forms. Lane RAW11, opened on Carl's
words "Yes, GO on downloads" (relayed by the opening session) for a rebuild of the failing gates from raw data.

**The row.** G11a, KiDS outer galaxy-galaxy lensing, rule 6 at P9: FAILS / FAILS on
`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` line 49. The deciding number is FBR1 A2's regrade
(`closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_g11a_audit.out`, R6cX CENTRAL): 0.5-1.1 Mpc data over model
+0.142 dex (+6.2 sigma) canonical, +0.139 (+6.0 sigma) alt; G3M -0.316 / -0.317; chi^2 319.0 / 316.9 on 48.

**What the gate's chain is made of.** Data: B21's Fig-3 ESD (Brouwer et al. 2021, KiDS-1000 isolated bright
lenses, 4 stellar-mass bins x 15 radii) with B21's analytic covariance, both as published (processed by the KiDS
team). Model: KRR1's harness (`closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.py`) with rule 6's layout
(RGK1) and FBR1 A2's counted-once fix, exec'd through ISO1's `build()`.

**Labels.**
- **RAW**: read by the record directly from a survey's raw catalogue (positions, ellipticities, weights, photometric
  redshifts as catalogued).
- **OURS**: computed by the record's own code from RAW inputs, with a choice the record made and can sweep.
- **EXTERNAL**: a number or a processing step taken from a data team or from a literature model, not recomputed here.

Reading of earlier lanes: KSY1 / HFG1 / KLG1 already restacked the raw shear with the record's estimator, but
every graded form so far (HFG1 "own", KLG1) puts the data on **B21's amplitude** through kappa_b (B21 / own over
0.08-0.45 Mpc), and grades on B21's correlation matrix. The gate row itself has never been graded on a data
vector free of B21's processing.

## A. Data side

| # | ingredient | in the gate's chain | label there | RAW11's route |
|---|---|---|---|---|
| A1 | source ellipticities e1, e2 and lensfit weights | inside B21's ESD | EXTERNAL (B21's processing of RAW) | **RAW**: DR4.1 gold catalogue `e1`, `e2`, `weight` (21,262,011 sources, on disk since June); KiDS-Legacy `e1`, `e2`, `weight` (40,894,394, on disk since KLG1) as the second catalogue |
| A2 | multiplicative shear bias m | B21's `bias (1+K)` column, from KiDS image simulations | EXTERNAL | **swept** m in {0, -0.02, -0.04}, uniform. An R-independent factor: it cancels exactly in the shape grade (checked as identity K-m), matters only in the absolute grade |
| A3 | additive shear bias c | B21 subtract the signal around random points | EXTERNAL | **OURS, swept**: (i) none; (ii) per-tile weighted mean e1, e2 removed (THELI_NAME tiles); (iii) uniform randoms subtracted |
| A4 | source photo-z and Sigma_crit | B21: per-source photo-z with the SOM-calibrated n(z) | EXTERNAL | **OURS, swept**: Sigma_crit at the point Z_B (the record's estimator); Sigma_crit^-1 averaged over a Gaussian p(z) (DR4.1: from Z_B_MIN / Z_B_MAX, the 68 % bounds; Legacy: width 0.05 (1 + Z_B), the catalogue has no bounds) |
| A5 | source-lens separation cut | B21: z_s > z_l + 0.2 on point z | EXTERNAL choice | **swept** cut z_B > z_l + {0.1, 0.2, 0.3} |
| A6 | boost / dilution by sources at the lens redshift | B21's own treatment | EXTERNAL | **OURS, swept**: boost off; boost on, B(R) = (weight sum per lens) / (weight sum per random) per mass bin and radius |
| A7 | random-point subtraction | B21's randoms | EXTERNAL | **OURS, swept**: off; on, with uniform sky randoms kept inside the lens footprint (a lens within 0.05 deg), each given a W10 lens's z (never placed on catalogue galaxies, KSY1's lesson) |
| A8 | lens photometric redshifts | ANNz2 (`zphot_ANNz2`, KiDS team), in `lr_lenses.npz` | EXTERNAL (team's photo-z of RAW photometry) | **swept**: ANNz2 and LePhare's `REDSHIFT` from the same bright-sample photometry (second photo-z method; matched by position) |
| A9 | distance-redshift relation in the estimator | B21: flat, Om 0.2793, h70 | EXTERNAL | the record's estimator: flat, Om 0.3, H0 70 (KSY1). Not swept; bounded: at z <= 0.5 a change of Om by 0.05 moves chi by <= 3 %, R and level alike (<= 0.013 dex, shape-neutral to first order). Stated as a limit |
| A10 | covariance | B21's analytic covariance | EXTERNAL | **OURS**: 200-patch jackknife over the lens sample, Hartlap-corrected; second form: B21's correlation x own sigma (HFG1's form), as fragility |
| A11 | absolute level | B21's amplitude (gate); kappa_b anchoring (HFG1, KLG1) | EXTERNAL | **OURS**: the shape grade fits a level per mass bin on the inner groups (0.08-0.45 Mpc) against our own model; the absolute grade uses our own calibration (A2, A4 swept) |
| A12 | radial binning | B21's 15 log bins 0.03-3 Mpc | OURS (copied edges) | same edges (KSY1's), so the model's radii are unchanged |

## B. Lens sample

| # | ingredient | in the gate's chain | label | RAW11's route |
|---|---|---|---|---|
| B1 | isolation criterion | B21's rule (no galaxy with > 10 % of M* within 3 Mpc projected, photo-z window), as the record implements it (W10, `lr_lenses.npz`, 181,477 lenses; ISO1's recount reproduces every lens) | OURS (rule copied from B21; positions RAW; neighbour z ANNz2 EXTERNAL) | **kept as the gate's sample.** Other isolations are information only (f20, f30 from `cfg96_isoflags.npz`; HF230 from LTP1's `hostfree.npz`), graded with their own models where the record has them. Changing the gate's sample is Carl's decision |
| B2 | stellar-mass bins | B21's edges on LePhare `MASS_MED` (log M* 8.5, 10.3, 10.6, 10.8, 11.0) | EXTERNAL (SED fit: IMF, SFH, dust, metallicity priors) | bins kept; the masses entering the model swept (C1) |
| B3 | early / late type | `typ` in `lr_lenses.npz` | OURS | kept; used only by the IMF term of C1 |

## C. Model side

| # | ingredient | in the gate's chain | label | RAW11's route |
|---|---|---|---|---|
| C1 | stellar masses | LePhare (Chabrier IMF assumed by the team) + KRR1's (c): +0.095 dex GAMA scale for all, +0.15 IMF shift on early types (bracket 0 to +0.24) | EXTERNAL | **swept**: all-type shift d_all in {-0.10, 0, +0.095, +0.24} (SFH / bottom-light, none, the record's GAMA scale, Salpeter) x early-type shift d_imf in {0, 0.15, 0.24}: 12 cells |
| C2 | cold gas | the record's formula M_gal = M* (1 + 10^(-0.69 log M* + 6.63)) (exact in `lr_lenses.npz`) | EXTERNAL (scaling relation) | **swept**: gas term x {0.5, 1, 2} |
| C3 | hot gas (circumgalactic medium) | none in the gate's M_b | EXTERNAL omission | **swept**: f_hot in {0, 1} x M* added to M_b, lenses and neighbours alike |
| C4 | baryon profile | point baryons (KRR1) | OURS | kept; at R >= 0.08 Mpc a disc or a hot halo inside 0.3 Mpc changes the projected mass by < 1 % except through its total, which C2 / C3 sweep |
| C5 | neighbour term (a1) | SLS1's excess pair counts, each neighbour with its own rule-6 halo outside r_ta, baryons only inside (FBR1 A2) | OURS (counts from RAW positions; masses through C1) | **swept**: a1 x {0, 1} (off is a bracket, not a rescue route) |
| C6 | two-halo term (a2) | KRR1: b xi_lin with Eisenstein-Hu P(k) and Tinker 2010 bias of an LCDM halo mass | **EXTERNAL, LCDM-calibrated** | kept only as FBR1's FAVOURABLE option. Any cell that passes only with a2 is labelled "rests on LCDM-calibrated a2" and cannot carry a rescue (standing rule: no LCDM machinery inside a verdict) |
| C7 | hosted-lens contamination (b) | c_F 0.013 (0.005-0.024), SLS3 / SLS4 | OURS | **swept** c_F in {0.005, 0.013, 0.024} |
| C8 | rule 6's layout, variant | RGK1 c (m, p: R_3 at M x 10^-+0.2) | OURS (adopted) | c primary; m / p as FRAGILE, as FBR1 |
| C9 | a0, footing | canonical 9.3603e-11, alt 1.1312e-10 m/s^2 | OURS | both, never pooled |

## D. Grader

| # | ingredient | gate | label | RAW11 |
|---|---|---|---|---|
| D1 | groups, lines | KRR1's: five radius groups, |A - 1| <= 2 sigma each, chi^2 p >= 0.01 | OURS | kept, applied to our data and covariance |
| D2 | words | CENTRAL passes -> PASSES; FAVOURABLE passes -> NOT DECIDED; else FAILS | OURS | kept, with the sweep of sections A and C added to the NOT DECIDED search (FROZEN_CRITERIA.md) |

## The count

EXTERNAL items in the gate's chain: A1-A11 (B21's processing), B2, C1, C2, C3, C6. RAW11 replaces A1-A11 with RAW
inputs and OURS choices (swept), sweeps B2 / C1 / C2 / C3 across stated brackets, and keeps C6 only inside the
corner it already lives in, labelled. B1 (the sample) is kept: the gate's sample is not this lane's to change.
