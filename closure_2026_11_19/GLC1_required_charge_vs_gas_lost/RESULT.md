# GLC1: HS, NO SINGLE p. Where the total mass is calibrated on lensing (eFEDS, eRASS1), the required cold dark energy charge follows the gas lost: q = d^-p with p = +0.98 +- 0.09 / +0.98 +- 0.14. But that is close to an algebraic identity. The one independent low-gas test, XXL with M-T masses, gives p = -0.12 +- 0.22. Every rule that works needs a total mass as input, so it is a statement, not a prediction. LCDM's universal-baryon closure needs the same total mass and fails the same way without it.

Criteria: `FROZEN_CRITERIA.md`, frozen before any q, d or p was computed (sha256 and UTC time in `FROZEN_SHA256.txt`; re-checked OK after the runs).
Amendments: `AMENDMENTS.md`. A1-A3 are POST HOC disclosures and reported-only readings; none changes a word.
- A1: the CCCP and CLASH f* proxies are lensing-derived.
- A2: how each non-lensing mass is calibrated against lensing.
- A3: star brackets.

The lane is not blind: the level results of CAG2, CAG5, SBC1, GPC1 and ESH1 were known. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. No rule is adopted. Nothing here says the data favour the framework over LCDM. The scorecard and `project_apeiron` are untouched. Nothing is committed and nothing was downloaded.

## Verdict
- **Frozen answer: HS, no single p.**
  - The pooled p over the four scales with power is +0.80 +- 0.07, but the chi2 is 37.1 / 3 (probability 4.5e-8).
  - XXL and eFEDS differ by 4.5 sigma.
  - The answer is unchanged under the IMF x 1.78 and ICL 0.40 star brackets (pooled +0.72 / +0.75, chi2 probability 1e-4 / 2e-7) and at h 0.686.
- **Where p ~ 1 holds, it is close to an identity.** With d taken from lensing, q_i = (1/(f_c d_i) - 1)/k_i exactly (KA6, to 8e-16). That curve gives p near 1 for any data.
  - eFEDS's M500 is the lensing-calibrated mass (b_WL ~ 1).
  - eRASS1's count-rate M500cat agrees with HSC lensing to +0.036 dex on these 62 clusters.
  - So d_nl ~ d_lens on these two scales (0.47 vs 0.54; 0.64 vs 0.69), and the fitted p = 1 mostly restates the identity. On ESH1, p from the lensing d is +1.04 +- 0.29, against +0.98 +- 0.14 from d_nl.
- **The one independent low-gas scale disagrees.**
  - XXL's total masses come from an M-T relation calibrated apart from these HSC data. They sit 0.27 dex above the HSC lensing masses, so XXL reads gas-poor (d_nl 0.48) yet needs no extra charge (q_sum 0.93). It gives p = -0.12 +- 0.22: H0 consistent, H1 excluded.
  - Its low-gas half gives p = +0.42 +- 0.18. H0 is strained (2-3 sigma) and H1 is excluded.
  - That conflict is between total-mass calibrations. The data cannot separate it from physics.
- **The massive clusters cannot tell.** CCCP (HSE, d_nl 1.00) and SPT (SZ, d_nl 0.81) have no root in p in [-3, 6], so they have no power. CLASH (HSE at r2500) gives -0.54 +- 0.35: H1 excluded at 4.4 sigma, because the record already over-predicts there by 0.04 dex.
- **Per object, H1 wins the chi2, but the sum level carries the frozen word.** Total chi2: p = 0 gives 463, p = 1 gives 222.
  - The win comes from ESH1 (+261), SPT (+10) and XXL (+7).
  - CCCP (-27) and CLASH (-11) prefer p = 0.
  - MUTATE (d_nl shuffled within samples) raises the H1 chi2 from 222 to 424: **BITES**.
- **Predictive or statement?**
  - Every d that makes p = 1 work is a total mass: hydrostatic, SZ, M-T, count-rate or lensing, each equal to or calibrated on a total mass. A rule "charge = X_nat x retained baryons / d" therefore needs the total mass as input. **It is a statement, not a prediction.**
  - No zero-constant predictive rule could be built from the non-lensing proxies on disk:
    - stars / gas: LoCuSS L_K, rho +0.53, p 0.0005. It tracks q.
    - ESH1 richness: rho -0.39, p 0.003. It tracks q.
    - T_X, BCG luminosity, K0, D_BCG and z do not track q.
  - Turning stars or richness into d needs a cosmic stellar fraction or a mass-richness relation, and that is a fitted or lensing-calibrated constant.
  - No BH masses are on disk for these samples (NOT EVALUABLE).

## The record already uses two different d
- **Clusters (form B):** the charge is X_nat = 5.27 per retained baryon, which assumes d = 1.
- **Galaxies (FRZ1 / FZS1 / PD1):** the charge is Xsh = 59.49 per retained central baryon. That is 11.28 x X_nat, so it assumes d = 0.090 = [(1 - FB)/FB]/Xsh, a fixed share-table median.
- So the record is "charge = X_nat x retained baryons / d_assumed" in both branches, with a different fixed d in each. Neither branch measures d per object.
- A p = 1 rule with a measured d would join the two branches. Its d needs a total mass, and on galaxies that is the abundance / share table, LCDM-like bookkeeping.

## Table (h 0.672, canonical = alt to 0; SBC1 primary measured stars)
q_sum = (sum M_lens - sum M_N) / (sum M_B - sum M_N). k is the record's charge per retained baryon inside the aperture. L(p=0) equals SBC1's level (KA3).

| scale (n) | non-lensing mass | f* | d_nl (median) | d_lens,S | q_sum | k | L(p=0) | p_hat (sum level) | H0 / H1 |
|---|---|---|---|---|---|---|---|---|---|
| LoCuSS (41) | none on disk | 0.13 | NOT EVALUABLE | 1.008 | 0.94 | 5.66 | -0.022 | n/a | - |
| CCCP (50) | M_hydro (r500,WL) | 0.14 | 1.000 | 1.010 | 0.94 | 5.68 | -0.022 | no root (L(p=1) -0.009) | no power |
| CLASH (19) | M2500,HSE | 0.14 | 0.845 | 0.885 | 0.90 | 6.80 | -0.041 | -0.54 +- 0.35 | consistent / excluded |
| SPT x HST (13) | M500,SZ | 0.09 | 0.806 | 0.851 | 1.01 | 6.38 | -0.018 | no root (L(p=1) -0.087) | no power |
| XXL (42) | M500,MT | 0.38 | 0.476 | 1.031 | 0.93 | 5.55 | -0.025 | **-0.12 +- 0.22** | consistent / excluded |
| XXL high-gas half | | | 0.548 | | 0.80 | | | -0.46 +- 0.39 | consistent / excluded |
| XXL low-gas half | | | 0.416 | | 1.44 | | | +0.42 +- 0.18 | strained / excluded |
| ESH1 eRASS1 x HSC (62) | M500cat (count rate) | 0.23 | 0.637 | 0.693 | 1.44 | 5.75 | +0.137 | **+0.98 +- 0.14** | excluded / consistent |
| ESH1 high-gas half | | | 0.735 | | 1.29 | | | +0.92 +- 0.26 | excluded / consistent |
| ESH1 low-gas half | | | 0.518 | | 1.96 | | | +1.03 +- 0.10 | excluded / consistent |
| eFEDS 2e14, z 0.35 (relation) | M500 (WL-calibrated) | 0.37 | 0.472 | 0.535 | 2.09 | 5.22 | +0.282 | **+0.98 +- 0.09** | excluded / consistent |
| X-COP (12) | HSE = the mass itself | 0.12 | 0.975 | 1.129 | 0.78 | 6.00 | -0.093 | identity only | - |

eFEDS bins (reported, not pooled):

| bin | f_gas | f* | d | q | p_hat | LCDM missing beyond Y_b |
|---|---|---|---|---|---|---|
| 5e13 | 0.041 | 0.60 | 0.42 | 2.91 | +1.24 +- 0.10 | +0.46 |
| 1e14 | 0.047 | 0.47 | 0.44 | 2.49 | +1.12 +- 0.09 | +0.44 |
| 2e14 | 0.054 | 0.37 | 0.47 | 2.09 | +0.98 +- 0.09 | +0.41 |
| 5e14 | 0.064 | 0.27 | 0.52 | 1.70 | +0.81 +- 0.14 | +0.36 |
| 2e14 at z 0.15 / 0.6 / 0.9 | | | | | +1.05 / +0.96 / +0.92 (0.72) | |

Fitted p per scale (sum level):

| scale | central | IMF x 1.78 | ICL 0.40 | h 0.686 |
|---|---|---|---|---|
| CLASH | -0.54 +- 0.35 | no power | -0.86 +- 0.46 | -0.35 +- 0.34 |
| XXL | -0.12 +- 0.22 | -0.72 +- 0.36 | -0.32 +- 0.26 | -0.06 +- 0.22 |
| ESH1 | +0.98 +- 0.14 | +0.88 +- 0.21 | +0.94 +- 0.16 | +1.06 +- 0.14 |
| eFEDS 2e14 | +0.98 +- 0.09 | +0.87 +- 0.14 | +0.94 +- 0.11 | |
| pooled (chi2 prob) | +0.80 +- 0.07 (4.5e-8) | +0.72 +- 0.11 (1.4e-4) | +0.75 +- 0.08 (2.5e-7) | |

Galaxies and groups (tabled, not fitted):
- ILC1 gives A = 1.02 for late types and 1.75 for early types, so q >= A (q ~ 1.0 and >= 1.75).
- No non-lensing total mass exists for these rows, so d is NOT EVALUABLE without LCDM's SHMR.
- The record's galaxy branch builds in d = 0.090.
- Group scale in form B currency is the eFEDS 5e13 bin above (q 2.9, d 0.42).

## Proxies (Spearman rho of log q_i; permutation p, 2000 draws; "tracks q" at p < 0.01)
| sample | proxy | rho | p | reading |
|---|---|---|---|---|
| LoCuSS | f* = 0.75 L_K,tot / M_gas | +0.53 | 0.0005 | **tracks q** (non-lensing) |
| LoCuSS | T_X / L_K,BCG / BCG fraction / lambda / z | -0.01 / -0.02 / -0.22 / +0.05 / -0.41 | 0.97 / 0.89 / 0.16 / 0.77 / 0.013 | no |
| CCCP | f* | +0.94 | 0.0005 | circular (A1: from M_WL) |
| CCCP | T_X / K0 / D_BCG / d_nl (HSE) | -0.25 / 0.00 / -0.17 / +0.05 | 0.07 / 0.97 / 0.23 / 0.74 | no |
| CLASH | f* / high-magnification flag / d_nl | +0.85 / -0.45 / +0.10 | 0.0005 / 0.06 / 0.66 | f* circular (A1); others no |
| XXL | T_X / f* / d_nl (M-T) | -0.39 / +0.41 / -0.41 | 0.11 / 0.09 / 0.09 | no (n 18 with sigma < 0.5) |
| ESH1 | f* (A22c at M500cat) / lambda / d_nl | +0.59 / -0.39 / -0.56 | 0.0005 / 0.003 / 0.0005 | **track q** (all need a mass relation) |
| SPT | d_nl (SZ) / f* (Chiu M*) | -0.86 / +0.28 | 0.0005 / 0.34 | d_nl **tracks q** per object; f* no |

- The per-object signal is real and points one way: gas-poor clusters need more charge. That holds for SPT with SZ masses, ESH1 with count-rate masses, and LoCuSS with K-band stars per gas.
- No proxy gives d without a total mass or a calibrated constant.

## LCDM, same rules
| scale | d_lens,S | missing baryons, raw | missing beyond Y_b (0.90; 0.85 at r2500) | log10(sum M_lens / sum M_nl) |
|---|---|---|---|---|
| LoCuSS | 1.008 | -0.01 | -0.12 | n/a |
| CCCP | 1.010 | -0.01 | -0.12 | +0.055 |
| CLASH | 0.885 | +0.11 | -0.04 | +0.007 |
| XXL | 1.031 | -0.03 | -0.15 | -0.266 |
| ESH1 | 0.693 | +0.31 | +0.23 | +0.036 |
| SPT | 0.851 | +0.15 | +0.05 | -0.039 |
| eFEDS 5e13 / 2e14 / 5e14 | 0.48 / 0.54 / 0.58 | | +0.46 / +0.41 / +0.36 | 0 by construction |

- LCDM's universal-baryon closure needs 23-46 % of the baryons beyond its simulated depletion to be gone on the eRASS1 and eFEDS scales, and none on massive clusters.
- Given the total mass, LCDM matches lensing to within 0.06 dex everywhere except XXL's M-T masses (-0.27).
- That is the same statement as p = 1 for form B. Both sides need the total mass to close the gas-poor systems, and neither predicts which systems lost gas.

## Checks
| check | result |
|---|---|
| KA1 LoCuSS base L_S (f* 0.034, h 0.672) | +0.0158 vs CAG2 +0.0158: PASS |
| KA2 eFEDS pivot base | +0.4398 vs CAG5 +0.4398: PASS |
| KA3 p = 0 with measured stars = SBC1 | LoCuSS -0.0216, CCCP -0.0223, CLASH -0.0406, XXL -0.0249, SPT -0.0182, eFEDS +0.2818: PASS |
| KA4 ESH1 62 clusters base | +0.2061 vs CAG2 A4 +0.206: PASS |
| KA5 SPT base | +0.0075 vs CAG5 +0.0075: PASS |
| KA6 d_lens identity | max relative deviation 8.3e-16: PASS (the identity is why d_lens is never used as a test) |
| footings | CCCP alt vs canonical: max relative difference in M_B 0 |
| re-run | the central run, repeated after adding the bracket switch, gives identical output apart from the runtime line |
| **MUTATE** (d_nl shuffled within CCCP, CLASH, XXL, ESH1, SPT; seed 23) | per-object H1 chi2 222.2 -> 423.8 (+201.6): **BITES**. Sum level: ESH1 p moves +0.98 -> +0.66; XXL and CLASH barely move, as expected for a sum statistic |
| hand estimate | ESH1 predicted p ~0.6, found +0.98. eFEDS ~0.9, found +0.98. XXL predicted ~1, found -0.12: **wrong**, because I did not check that XXL's M-T masses sit 0.27 dex above lensing. Massive samples: "cannot tell", correct |

## Limits
1. **Every d is a total mass in disguise.** The test of p is only as independent as the mass calibration.
   - eFEDS and ESH1 masses are lensing-calibrated.
   - XXL's M-T relation (Lieu+16, CFHTLenS-calibrated) disagrees with the HSC masses by 0.27 dex.
   - HSE masses exist only for massive clusters, where d ~ 0.85-1.
2. **XXL's lensing masses are low S/N.** They are posterior means with priors, and only 18 of 42 have sigma < 0.5.
3. **The eFEDS rows are relation-level.** They are not per-object, and the other bins share the same relations.
4. **ESH1 here is the per-cluster aperture statistic** at r500,WL (CAG2 A4 form), not ESH1's stacked shear bands.
5. **Stars.** These are SBC1's relations; the CCCP and CLASH stars are evaluated at the lensing mass (A1). Stars are assumed to follow the gas, as in the record.
6. **Galaxies and groups are tabled, not fitted.** The CAG6 ledger is in bare-law currency.
7. Nothing was downloaded. One process, single-threaded.

## Run (from this folder)
```
python3 -I glc1.py              # 46 s -> glc1_results.json, glc1.out
python3 -I glc1.py --mutate     # 20 s -> glc1_results_MUTATE.json, glc1_MUTATE.out (reads glc1_results.json)
python3 -I glc1.py --imf1.78    # ~45 s -> glc1_results_imf1.78.json, glc1_imf1.78.out (A3)
python3 -I glc1.py --icl40      # ~45 s -> glc1_results_icl40.json, glc1_icl40.out (A3)
```
Read only:
- CAG2's `cag2_grade.py` and CAG5's `cag5_grade.py`, each exec'd up to its read-out.
- SBC1's `sbc1_stars.py` and `sbc1_stars.json`.
- ESH1's `esh1_clusters.json`.
- `_external_data/cag2/`: Mahdavi 2013 tables 1-2, Mulroy 2019 observables table.
