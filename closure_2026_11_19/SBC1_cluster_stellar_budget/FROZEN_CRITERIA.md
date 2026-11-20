# SBC1 frozen criteria: measured per-cluster stellar masses in place of the record's f* (cluster stellar budget)

Written 2026-11-19 BEFORE any stellar mass was extracted into this lane and BEFORE any model-vs-data number was computed here.
Hash and UTC time in `FROZEN_SHA256.txt`. Amendments go in `AMENDMENTS.md` before the result they affect.
The lane is not blind: CAG1, CAG2, CAG3, CAG4, CAG5, ESH1 and OCS1 results are known (numbers quoted below).
kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed.
Nothing here edits the scorecard, any row or `project_apeiron`. No rule is proposed or adopted. Nothing is committed.

## What was looked at before freezing (disclosed)
- **The record's f\*** (= M_star / M_gas, applied as Mb = Mg (1 + f\*), constant with radius, CFG408 / X71 structure):
  - 0.034 = CFG922 A1 central: KiDS DR4 bright LePhare census of BCG + member galaxies inside a projected 0.5 Mpc cylinder,
    divided by the gas in the same cylinder; IMF Chabrier (stated "provisional" in CFG922); no ICL (CFG922 1b NOT TESTABLE).
  - 0.0615 = median of 7 X-COP `*_mstar.fits` profiles, M*(<R500) / M_gas(<R500); IMF not stated in the files; no ICL term known.
  - Before 10-27 the record used f\* = 0.20 (X43, "stars = 20 % of gas"); CFG408 / X71 replaced it by the two measured values.
- Prior lanes' numbers: ESH1 H-Z combined form B L_out +0.2392 +- 0.0278 (canonical, f\* 0.034, h 0.672), +0.2519 (h 0.686),
  +0.2253 / +0.2380 (f\* 0.0615). CAG1 S1 (K18 at catalogue M500, median f\* 0.204): Delta +0.073 (closes). CAG2 LoCuSS L_S +0.005
  to +0.029 +- 0.016, CCCP +0.004 to +0.029 +- 0.020, CLASH -0.021 to +0.002 +- 0.027, XXL +0.082 to +0.108 +- 0.047; CAG2's
  measured-stars brackets move L_S by -0.03 to -0.06. CAG5: SPT x HST L_S -0.01 to +0.03 +- 0.074; eFEDS pivot +0.43 to +0.45.
  CAG3 base (record grader via SHP20's driver): G-OUT-M3 +4.41 / +4.07 (f\* 0.034), +4.13 / +3.81 (0.0615); X-COP mean +0.013 / +0.005;
  groups Z +1.62 identical at both f\*; G-MID-T3 +2.17 / +2.54; G-IN-all -0.49; KiDS key line |Z| <= 2, X-COP |mean| <= 0.05 and rms <= 0.10.
- Literature read before freezing (on disk; no download in this lane):
  - Kravtsov, Vikhlinin & Meshcheryakov 2018 (K18; arXiv 1401.7329, text in `_external_data/cag1/`): Table 1, 9 clusters, M*,BCG
    (extrapolated, includes the BCG envelope / ICL) + M*,non-BCG inside R500, M500 from X-ray (HSE / Y_X); Table 2 (21 clusters with
    Gonzalez+13) log M*,tot = 12.71 + 0.59 (log M500 - 14.5), scatter 0.11 dex. **Chabrier IMF.** Four of the nine are X-COP clusters
    (A2142, A2029, A85, A1795).
  - Akino et al. 2022 (A22; HSC-XXL, arXiv 2111.10080, ar5iv text in `_external_data/cag5/`): 136 XXL groups / clusters,
    ln(M* E(z) / 1e12) = 0.76 + 0.85 ln(M500 E(z) / 1e14), ln(M_g E(z) / 1e12) = 1.95 + 1.29 ln(...), true (WL-calibrated) M500;
    BCG + satellites from cmodel photometry within r500,WL; **Chabrier IMF** (Salpeter would be x ~1.5); **no ICL**; their own
    estimate (after Huang+18): BCG + ICL within 100 kpc is 1.3-1.4 x the cmodel BCG mass; M_BCG / M* ~ exp(-1.68) ~ 0.19 at 1e14.
    (CAG5's FROZEN text called it a "measured-stars bracket"; it is Chabrier, so CAG5 needed no IMF conversion.)
  - Chiu et al. 2018 (C18; SPT, arXiv 1711.00917): per-cluster M_star = BCG + satellites inside R500 from Le Phare SED fits,
    **Chabrier IMF**, no ICL; C18 converts Gonzalez+13 to Chabrier by x 0.76 (while K18 finds no offset to G13 at 50 kpc).
  - Mulroy et al. 2019 (LoCuSS, arXiv 1901.11276, tex on disk): L_K,tot of member galaxies inside r500,WL (K band, background corrected),
    no ICL, no stellar mass or IMF given (luminosity only); BCG = 5.8 % of L_K.
  - ICL beyond the catalogues: not downloaded. Literature recalled (provisional): Montes & Trujillo 2018 ICL fractions ~7-23 % of total
    cluster stellar light; Zhang et al. 2024 (DES Y6 ICL) strong mass dependence of ICL. Their numbers are not used except to set the
    ICL bracket below.
- **No CCCP or CLASH per-cluster stellar mass catalogue is on disk or known to me**; WtG and CHEX-MATE are not used (CAG2 limit 6).

## Catalogues chosen (before extraction)
| id | catalogue | per-cluster or relation | IMF | ICL | used for |
|---|---|---|---|---|---|
| K18 | Kravtsov+18 Table 1 (9) and Table 2 (21-cluster relation) | per cluster (9) + relation | Chabrier | included | bracket everywhere; X-COP direct (4) |
| A22 | Akino+22 Table 1 relation | relation (WL-calibrated true M500) | Chabrier | no -> add f_ICL | **primary relation** for eRASS1 x HSC, KiDS, CCCP, CLASH, XXL, eFEDS, X-COP (others) |
| C18 | Chiu+18 Table 2 per-cluster M_star (via CAG5's `cag5_spt.json`) | per cluster | Chabrier | no -> add f_ICL | SPT x HST |
| M19 | Mulroy+19 L_K,tot (via CAG2's `cag2_samples.json`, transcribed there from `sr_obs_table.tex`) | per cluster | none (L_K) -> Upsilon_K | no -> add f_ICL | LoCuSS |
| XC | X-COP `*_mstar.fits` (the record's 0.0615) | per cluster (7) | unstated | unknown | X-COP bracket only |

Gonzalez+13, Burke / Montes CLASH ICL, LoCuSS / CCCP stellar masses beyond L_K, eFEDS stellar masses: not on disk, not downloaded
(disk is critical); K18's 21-cluster relation contains G13.

## Stellar mass rules (frozen)
- **A22c** (primary relation): M* = A22(M500, z) x (1 + f_ICL), with E(z) of flat Om 0.3, h 0.7; f_ICL central **0.07**
  (= 0.35 x M_BCG / M* ~ 0.35 x 0.19, A22's own Huang+18 estimate), bracket **0** and **0.40**.
- **K18**: M* = 10^(12.71 + 0.59 (log10 M500 - 14.5)) (includes ICL; no add-on); the 9 Table 1 clusters use BCG + non-BCG directly where matched.
- **C18**: M* = M_star(C18) x (1 + f_ICL); clusters without M_star get the sample median M_star / M_ICM (CAG5 A1 rule).
- **M19**: M* = Upsilon_K x L_K,tot x (1 + f_ICL); Upsilon_K central **0.75** (Chabrier, old populations; recalled, provisional),
  bracket **0.60 / 0.95**; clusters without L_K get the sample median M* / M_gas.
- **IMF bracket**: all stellar masses x **1.5** (A22's own Salpeter / Chabrier factor) and x **1.78** (0.25 dex, CFG922's factor).
- f\* = M* / M_gas at the same aperture, per cluster, then used exactly as the record uses f\* (Mb = Mg (1 + f\*), constant with radius).
- Mass argument M500 per sample: eRASS1 x HSC: catalogue M500 (as CAG1); KiDS stack: X7's M500 (x 1e13); LoCuSS / CCCP: the paper's
  lensing M500 (circular in a 0.03-dex lever; stated as a limit); CLASH: Umetsu M500; XXL: M500,MT; SPT: M500,SZ; eFEDS: the relation
  pivot M500; X-COP: Ettori 2019 M500 (`xcop_r500_ettori2019.json`).
- Gas: each lane's own measured gas, unchanged (ESH1 chain: MGAS500 x 10^0.005; CAG2 per sample; CAG5 per sample; X-COP fgas files at
  R500, q = 1; KiDS X7 Mgas500). CLASH: M_gas500 = Mgas2500 x the record shape ratio r2500 -> r500 (CAG2's `shape_ratio`).

## Keys and statistics (code reused read-only)
1. **H (headline)**: ESH1 H-Z combined form B L_out (1.9-3.05 h70^-1 Mpc), ESH1's grader exec'd read-only (as CAG1), per-cluster f\* by A22c.
   Cells: h 0.672 / 0.686 x footing canonical (a0 9.3603e-11) / alt (1.132e-10). Words from ESH1's word function.
2. **Per-cluster lensing samples** (CAG2 grader exec'd read-only; L_S = log10 sum M_lens / sum M_pred with bootstrap sigma; CAG2 words):
   S1 LoCuSS (M19), S2 CCCP (A22c), S3 CLASH (A22c), S4 XXL (A22c). Same four cells.
3. **CAG5 samples** (CAG5 grader exec'd read-only): SPT x HST all 13 (C18); eFEDS E1 pivot 2e14 / z 0.35 and the 5e13 cell (A22c). Same cells.
4. **Record grader** (CAG3's driver text, mode "off", outputs in this lane's own cache; record files read-only): constant-f\* jobs at
   f\* = 0.034 (KA), 0.10, 0.15, 0.20, 0.30, 0.45, both footings, both h. Each key is read at its sample's measured f\* by linear
   interpolation of its Z (or X-COP mean / rms) in log10(1 + f\*): KiDS keys at the median A22c f\* of X7's 326 clusters (M3 keys also
   reported at the heavy-tercile median), X-COP at the median measured f\* of the 12 X-COP clusters (K18 direct for the 4 matched,
   A22c for the others), groups at the KiDS f\* (the groups key was f\*-independent in CAG3; confirmed or amended). If f\* falls outside
   0.034-0.45 the nearest job is used and the value flagged EXTRAPOLATED. SPARC: grader output identical to the 0.034 job.

## Words (frozen)
Base = the record's chain at f\* 0.034 (and 0.0615) as stored by the earlier lanes. Measured = this lane's primary stars.
- **CLOSES**: H reads PASSES (|Z| <= 2) on every cell (both h, both footings), and no key BREAKS.
- **PARTLY**: L_H(base, h 0.672, f\* 0.034) - L_H(measured, h 0.672) >= 0.03 dex, H still not PASSES, no key BREAKS.
- **NO CHANGE**: that reduction < 0.03 dex.
- **BREAKS <keys>**: a key that passes at base (both record f\* values) fails with measured stars:
  a sample PASSES -> STILL FAILS or FAILS LOW; a record-grader KiDS key |Z| <= 2 -> |Z| > 2; X-COP |mean| > 0.05 or rms > 0.10;
  groups |Z| > 2; SPARC output changed. Written after the headline word ("PARTLY; BREAKS X-COP").
- **STRAINS <keys>** (qualifier, not a break): a sample PASSES -> NO VERDICT (over 2, offset < 0.12 dex).
- **FRAGILE**: any bracket changes the headline word or the set of BREAKS keys: K18 in place of A22c (and of C18 / M19),
  f_ICL 0 / 0.40, IMF x 1.5 / x 1.78, Upsilon_K 0.60 / 0.95, h 0.686, alt footing.
- Reported only, no word: H with measured stars plus CAG1's G1 gas normalisation (x 1.091); LCDM same-rules baryon test with the
  measured stars (CAG2 / CAG5 code); Newton on baryons.

## Hand estimate (before any run)
- eRASS1 A22c f\* at median M500cat 3.2e14, z ~0.25: M* ~ 5.7e12 x 1.07 = 6.0e12; M_gas ~ 0.080 x 3.2e14 = 2.6e13 -> f\* ~ 0.23 (K18 0.20).
  CAG1's ratio (Delta 0.073 per Delta log(1+f\*) 0.066) gives Delta ~ +0.08: **L_H ~ +0.16 +- 0.03 (Z ~ 5.7) -> PARTLY**.
  Salpeter x 1.78: f\* ~ 0.41, L_H ~ +0.10 (Z ~ 3.5), still PARTLY.
- LoCuSS: Upsilon_K 0.75 x L_K ~ 14e12 x 1.07 / M_gas ~ 0.8e14 -> f\* ~ 0.14; L_S drops by ~ 0.05 to about -0.04 (Z ~ -2.5): **STRAINS LoCuSS**.
  CCCP A22c at ~7e14: f\* ~ 0.13 -> L_S ~ -0.03 (Z ~ -1.5 to -2): PASSES or STRAINS. CLASH PASSES. XXL (A22c f\* ~ 0.3 at 1e14) moves down 0.08, PASSES or NO VERDICT.
- SPT: C18 f\* ~ 0.1 -> L_S ~ -0.03, PASSES. eFEDS pivot: CAG5 already ran A22 (f\* ~ 0.4): ~ +0.29 + ICL -> ~ +0.28, STILL FAILS.
- X-COP: f\* ~ 0.08-0.10 -> mean ~ -0.005, passes. KiDS: data above prediction in every key except G-IN (-0.5): more stars cannot break KiDS; MID T3 improves.
- Expected word: **PARTLY [STRAINS LoCuSS (CCCP)]**, no BREAKS; FRAGILE unlikely on the headline.

## Checks (frozen)
- **KA1**: K18 relation at catalogue M500 on H (canonical, h 0.672, base gas) reproduces CAG1's S1 central Delta +0.073 within 0.002,
  and the base reproduces ESH1's +0.2392 within 0.001.
- **KA2**: CAG2 S1 LoCuSS canonical|0.034|0.672 L_S reproduced within 0.001 of `cag2_results.json`; CAG2's own measured-stars bracket
  (0.008 L_K / M_gas) reproduced within 0.001.
- **KA3**: CAG5 SPT all-13 L_S at canonical|0.034|0.672 reproduced within 0.001 of `cag5_results.json`.
- **KA4**: the record-grader job at f\* 0.034 reproduces CAG3's cached BASE_0.034 (G-OUT-M3 Z within 0.005, X-COP mean within 0.001).
- **KA5**: A22 transcription: at M500 E(z) = 1e14, M* E(z) = e^0.76 x 1e12 = 2.14e12 and M*/M_g = e^-1.19 = 0.304 (pure arithmetic of the coded relation).
- **KF**: footings: H canonical vs alt profile identical (as ESH1), or graded separately.
- **MUTATE (must bite)**: every per-cluster stellar mass x 10 (decimal unit slip). Bites if H moves by > 0.05 dex and LoCuSS L_S moves
  by > 0.05 dex. A mutant that does not bite makes the lane NO VERDICT.
