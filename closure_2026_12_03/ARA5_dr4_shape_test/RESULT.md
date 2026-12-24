# ARA5 result: which separation-dependence the DR4 wide binaries allow (POST HOC, information only)

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** with a free scale "Newton disfavoured" does not stand; with the full error it reads MARGINAL.

Criteria: `FROZEN_CRITERIA.md` (commit 8e9cb98433, committed alone before any code). Code `ara5.py`; output `ara5.out` / `ara5.json`; mutant `ara5_MUTATE.out` / `.json`; post-result K2 diagnostic `ara5_k2_diag.py` / `.out`. Wall time 64 s for the main run.

**Status.** POST HOC. Information only. Statistical errors only. No registered weight in either direction. The registered systematic error does not exist yet. These words are not theory verdicts, and nothing here says the data confirm or support a theory. Contamination by unseen companions can only raise the velocity ratio. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Checks and twins

| item | outcome |
|---|---|
| K0 pipeline mirror bit-identical to `wbp.make_population` | PASS |
| K1a Newton gives r_b = 0 in every bin (catalogue route and pipeline-population route) | PASS |
| K1b Newton through the pipeline: gamma_inf 0.9937 / 0.9937 (line \|g - 1\| < 0.03) | PASS |
| K2(a) CW1's DR3 Q_pred for PQ: +0.0514 / +0.0542, identical to CW1 | PASS |
| K2(b) CW1's PQ gamma_inf: canonical 1.1487 vs 1.149 (ok); alt 1.1762 vs 1.208 +- 0.007 | **FAIL as frozen (alt)** |
| K3 DP8's code on the DR4 catalogue reproduces the seven printed r_b and errors to 4 decimals | PASS |
| T1 swapping measured bins 1 and 7 changes chi2_0 of M1 canonical (37.47 -> 52.40) | PASS |
| T2a constant boost 1.05 into a 7,416-pair Newtonian mock: recovered weighted r_b +0.0516 +- 0.0080 | PASS |
| T2b pipeline recovers its declared shape: 1.00 -> 0.9937, 1.1614 -> 1.1525 (tol 0.02) | PASS |
| Mutant (nu = 1): M1, M2, M3, M4 all collapse onto Newton exactly, M5 unchanged | bites |

**K2(b) explained (post-result diagnostic, not a check).** CW1's quoted +- 0.007 (alt) and +- 0.027 (canonical) are the SD of only 4 realisations. With 16 fresh realisations, CW1's own PQ configuration gives 1.1972 (SD 0.0172, SE 0.0043) alt and 1.1616 (SD 0.0180) canonical: 1.1 and 1.3 times the SE of the difference from CW1's numbers. The gap is realisation noise; CW1's alt spread 0.007 was small by chance. CW1's gamma_inf route never reads a catalogue, so "DR3 geometry" applies to K2(a) only, which reproduces exactly. **Consequence for the tables:** every predicted gamma_inf below is a mean of 4 realisations with per-realisation SD about 0.017, so its own error is about 0.009 (0.2 sigma_fit). Two words sit near a d_gamma edge: M3a r_s = 8 alt (-1.95) and M3b r_s = 8 canonical (-2.95).

## Table, canonical footing (a0 9.36e-11; gamma-hat 1.1375 +- 0.0475; chi2 over 7 bins, p_0 at 7 dof, p_c at 6 dof)

| model | gamma_inf (4-real. SD) | d_gamma | chi2_0 (p_0) | c, chi2_c (p_c) | word, no offset | word, contamination |
|---|---|---|---|---|---|---|
| M0 Newton | 0.9937 (0.016) | +3.03 | 27.7 (2.5e-4) | 1.044, 5.1 (0.53) | DISFAVOURED | DISFAVOURED (by gamma) |
| M1 Arm A (QUMOND, registered nu, 1.778e-10) | 1.1656 (0.016) | -0.59 | 37.5 (3.8e-6) | 1.000, 37.5 | DISFAVOURED | DISFAVOURED |
| M2 isotropic EFE | 1.2462 (0.019) | -2.29 | 62.7 (4e-11) | 1.000, 62.7 | DISFAVOURED | DISFAVOURED |
| M3a Arm A screened, best r_s = 8 kAU | 1.2050 (0.019) | -1.42 | 9.3 (0.23) | 1.000, 9.3 (0.16) | ALLOWED | ALLOWED |
| M3a r_s = 5 kAU | 1.2019 | -1.36 | 17.4 (0.015) | 17.4 (0.008) | MARGINAL | MARGINAL |
| M3a r_s <= 3 kAU | 1.166-1.186 | -0.6 to -1.0 | 28-37 | same | DISFAVOURED | DISFAVOURED |
| M3b isotropic screened, best r_s = 8 kAU | 1.2775 (0.022) | -2.95 | 21.1 (3.6e-3) | 21.1 (1.7e-3) | MARGINAL | DISFAVOURED |
| M3b r_s <= 5 kAU | 1.246-1.283 | -2.3 to -3.1 | 36-63 | same | DISFAVOURED | DISFAVOURED |
| M4a MI, Galactic field ignored | >= 1.500 (grid edge) | < -7.6 | 1198 | 1198 | DISFAVOURED | DISFAVOURED |
| M4b MI, Galactic field in quadrature | 1.1881 (0.015) | -1.07 | 107 (3e-20) | 107 | DISFAVOURED | DISFAVOURED |
| M5 MOND benchmark 1.33 | 1.33 | -4.05 | 118 | 118 | DISFAVOURED | DISFAVOURED |
| M5 framework-as-MG 1.137 (declared shape) | 1.137 | +0.01 | 4.5 (0.72) | 1.000, 4.5 (0.60) | ALLOWED | ALLOWED |
| M5 framework-MI 1.09 (declared shape) | 1.09 | +1.00 | 2.6 (0.92) | 1.008, 1.9 (0.93) | ALLOWED | ALLOWED |

M3a scan: best r_s 8 kAU, Delta chi2 <= 1 range {8} only (grid end; larger r_s not scanned). M3b scan: best 8 kAU, range {8} (grid end).

## Table, alt footing (a0 1.13e-10; gamma-hat 1.1575 +- 0.0487)

| model | gamma_inf (SD) | d_gamma | chi2_0 (p_0) | c, chi2_c (p_c) | word, no offset | word, contamination |
|---|---|---|---|---|---|---|
| M0 Newton | 0.9937 (0.015) | +3.36 | 27.7 (2.5e-4) | 1.044, 5.1 (0.53) | DISFAVOURED | DISFAVOURED (by gamma) |
| M1 Arm A | 1.2044 (0.018) | -0.96 | 74.5 (2e-13) | 1.000, 74.5 | DISFAVOURED | DISFAVOURED |
| M2 isotropic EFE | 1.2925 (0.021) | -2.77 | 111.9 | 111.9 | DISFAVOURED | DISFAVOURED |
| M3a best r_s = 8 kAU | 1.2525 (0.019) | -1.95 | 18.6 (9.4e-3) | 18.6 (4.8e-3) | MARGINAL | MARGINAL |
| M3a r_s <= 5 kAU | 1.204-1.252 | -1.0 to -1.9 | 37-74 | same | DISFAVOURED | DISFAVOURED |
| M3b best r_s = 8 kAU | 1.3337 (0.018) | -3.62 | 38.1 (2.9e-6) | 38.1 | DISFAVOURED | DISFAVOURED |
| M4a MI, no field | >= 1.500 (grid edge) | < -7.0 | 1477 | 1477 | DISFAVOURED | DISFAVOURED |
| M4b MI, field in quadrature | 1.2200 (0.022) | -1.28 | 183 | 183 | DISFAVOURED | DISFAVOURED |
| M5 MOND 1.33 | 1.33 | -3.54 | 111.5 | 111.5 | DISFAVOURED | DISFAVOURED |
| M5 framework-as-MG 1.137 | 1.137 | +0.42 | 4.2 (0.75) | 4.2 (0.64) | ALLOWED | ALLOWED |
| M5 framework-MI 1.09 | 1.09 | +1.39 | 2.8 (0.90) | 1.009, 1.9 (0.93) | ALLOWED | ALLOWED |

M3a scan: best 8 kAU, range {8} (grid end). M3b scan: best 8 kAU, range {8} (grid end).

Predicted r_b per bin for every model and both footings are in `ara5.out` (and `ara5.json`). Measured: +0.031 +0.029 +0.081 +0.063 +0.073 +0.049 +0.104.

## What the numbers say (information only)

- The single-number fit (gamma_inf) does not separate the law models: Arm A's 1.166 / 1.204 sits within 1 sigma_fit of gamma-hat. The binned shape does. Every unscreened external-field law (M1, M2, M4b) predicts r_b rising to 0.15-0.26 beyond 7 kAU, while the measured bins stay at 0.05-0.10; chi2_0 37-183 for 7 bins. A contamination factor c >= 1 cannot help them (it can only raise the ratio, and they already sit above the data), so c pins at 1.
- Newton fails the shape with no offset (chi2 27.7) but a constant c = 1.044 fits it well (chi2 5.1, p 0.53). Its "DISFAVOURED" in both columns comes from gamma (+3.0 / +3.4 sigma_fit), which takes no contamination into account; the r_b statistic alone cannot tell Newton plus a 4 % multiplicative contamination from the low-amplitude shapes below.
- What passes the shape: the pipeline's declared shape at 1.137 or 1.09 (r_b 0.02-0.13), and Arm A switched off inside about 8 kAU (canonical ALLOWED, alt MARGINAL). The best screening radius sits at the top of the frozen grid on every scan, so the allowed r_s may be larger than 8 kAU; not scanned.
- The isotropic response (M2 / M3b) is DISFAVOURED or MARGINAL at every r_s; MOND 1.33 and modified inertia without the Galactic field are DISFAVOURED at every reading.

## Conventions, limits, what was not done

- r_b predictions: CW1's catalogue-pair route (40 orbits per DR4 pair, KT21 eccentricities alpha = 1.2, Galactic-centre direction from l, b, CW1's seeds). No Gaia noise added; the measured r_b is normalised to the pipeline's thermal-eccentricity Newtonian population with noise. Cross-check on the pipeline's own population (thermal eccentricities, noise, mu-averaged M1) gives the same outer-bin levels (M1 canonical +0.156 at 10-30 kAU on both routes), lower inner bins by about 0.01-0.015; printed in `ara5.out`. Bin-to-bin correlations of the model MC error are ignored (MC error is small next to the registered errors).
- M1 is CW1's QUMOND solver with the registered kernel, not the one-field AQUAL solve of Amendment 10 (time budget); the pipeline route uses CW1's mu-averaged boost; total-mass composition only.
- M4 are the simplest algebraic stand-ins for modified inertia, not a full theory (no orbit averaging, no non-locality in time, no self-consistent orbits). M4a's gamma_inf hits the pipeline's grid ceiling 1.50 in all realisations (printed as "1.5000 (number)" in `ara5.out`, a display slip: it is a lower bound, not a benchmark number).
- M5's r_b uses the pipeline's declared shape at the benchmark amplitude; it says nothing about a law.
- gamma_inf predictions carry about 0.009 realisation error each (4 realisations; see K2). Not repeated with more realisations for every model.
- Not done: AQUAL in place of QUMOND; r_s beyond 8 kAU; Gaia noise in the catalogue-pair route; per-star composition for M1.
