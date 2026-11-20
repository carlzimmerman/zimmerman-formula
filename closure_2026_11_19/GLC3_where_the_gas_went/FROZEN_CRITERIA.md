# GLC3 frozen criteria: where the gas went (count the measured outskirts gas, not a beta-model extrapolation)

Frozen 2026-11-19 before any graded number. Hashes and UTC time in `FROZEN_SHA256.txt`. Amendments go in `AMENDMENTS.md` before
the result they affect. kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory
closed. Every rule here is NOT ADOPTED. Nothing here says the data favour the framework over LCDM. Scorecard and `project_apeiron`
untouched; nothing committed. The lane is not blind (CAG2, CAG3, CAG5, ESH1, GPC1, SBC1, K2B1, K2S1 results known).

## 0. Question
The record extends gas beyond R500 with the X-COP slope (-2.777) normalised to the measured M_gas500 (beta model inside), out to
r_ta, so gas missing inside R500 is simply absent. Hypothesis: that gas was pushed out and is measured beyond R500 by stacks. If
the record counted the measured outskirts gas, does the charge rise where the data ask (gas-poor clusters and groups) without
breaking the gas-rich keys?

## 1. Sources (read in full text into `_external_data/glc3/`, arXiv HTML; X-COP files already on disk)
| id | source | what it gives | halo-mass calibration | LCDM-model dependence |
|---|---|---|---|---|
| XC | X-COP (Eckert+19 / Ettori+19 files `real_research/data/xcop/*/fgas_profile.fits`) | M_gas(<x R500) per cluster to x_max 1.5-2.1; 11 clusters with x_max >= 1.5 | hydrostatic (NFW fit) | R500 from HSE NFW fit; gas ratio itself is gas / gas |
| K26 | Khalil+26, arXiv 2608.17735 (2MRS x eRASS1, 25 groups) | f_gas,500 = 4.32 +- 0.42 % at median M500c 2.54e13; f_gas,200 = 5.78 +- 0.69 % at median M200c 10^13.57; stacked SB beta 0.38 -> 0.76 +- 0.19 beyond R500 | as in the paper (Sect. 3.3, scaling / dynamical); taken as quoted | M_gas200 / M_gas500 uses the quoted medians only (no profile) |
| P24 | Popesso+24, arXiv 2411.16555 (eFEDS x GAMA stacks + CHEX-MATE eROSITA stack of Lyskova+23) | f_gas,500 = 2.23e-7 M500^0.39; f_gas,200 = 2.09e-6 M200^0.33 | optical-luminosity mass proxy; M500 from M200 by NFW + Dutton-Maccio c(M) | yes (NFW conversion) |
| H25 | Hadzhiyska+25, arXiv 2507.14136 (ACT DR6 kSZ + CMB lensing, DESI LRG / BGS) | projected f_gas/(Ob/Om) ~ 0.3 at R <~ 1', consistent with 1 at R >~ 5' ("2-3 virial radii") for log M_h ~ 13.2 (M_sun/h) | CMB lensing + HOD (AbacusSummit) | yes (halo model) |
| D26 | DESI DR2 x ACT DR6 LRG kSZ Part I, arXiv 2604.19744 | kSZ gas "out to ~3.5 Mpc/h" around z 0.8 LRGs; qualitative only | HOD | yes |
Not read in full (not used for numbers): Schaan+21 / Amodeo+21 (CMASS), Lyskova+23 (enters through P24), FRB DM constraints (the
record's GH6 showed localized FRBs have no power here), Ried Guachalla+25 (2503.19870), Siegel+26 (quoted by K26 only).

## 2. Outskirts gas model per mass (M1, NOT ADOPTED) and its variants
Code: `glc3_gas.py` (GLC3_SRC). Inside R500 the record's gas is unchanged (measured M_gas500, beta model). Beyond R500:
M_gas(<x R500) = M_gas500 [1 + k (x^p - 1)/p], p = 3 - s (power-law density beyond R500, continued to r_ta).
(k, s) are linear in log10 M500 between the anchors, clamped outside; M500 = 500 rho_c(z) (4/3) pi R500^3 from the record's own
R500 on the native background (no new mass input). Stars: f* x the RECORD gas profile (unchanged stars; only gas changes).
- **Group anchor (K26):** log M500 13.405; G200 = f200 M200 / (f500 M500) = 1.957 at x200 = 1.541 (from the quoted medians);
  s = 3 x 0.76 = 2.28 (stacked SB beta beyond R500).
- **Cluster anchor (XC):** log M500 14.751 (median of the 11); G(1.5) = 1.547 (median of the 11, measured); s = 2.7774 (the
  record's GS1 slope from the same files).
- **Variants (brackets, FRAGILE test):** P24 = both G200 from P24's two relations at the two anchor masses (x200 and M200 from
  NFW, Dutton-Maccio 2014 c200c at z 0.05 via colossus), slopes as primary. UP / DN = group anchor G200 x (1 +- 0.155, the quoted
  f500 and f200 errors in quadrature) with s = 3 (0.76 -+ 0.19). CL = group slope set so that group-anchor gas inside 3 R200c
  equals 0.9 x (1/(1 + X_nat)) x M_NFW(< 3 R200c) (H25's closure at 2-3 virial radii, 10 % of baryons in stars; NFW DM14), G200 as
  primary. CL uses an LCDM total-mass profile and is flagged as such.
- **MUTATE:** the model's change in gas sign-flipped (2 M_rec - M_model, floored at M_gas500, monotone).

## 3. Readings and grading
Two charge readings, each with the M1 gas:
- **R2 (primary reading):** the record's own layout (zn1_fn "fs" mode, charge X_nat x baryons inside the fair-share R2), unchanged.
- **K2 (second reading):** CAG3's K2 rule (`cag3_rules.py`, mode K2: charge X_nat x M_b,tot at r_ta on the zoom profile).
Stars: record f* (0.034, 0.0615) and SBC1 measured stars (A22c + 7 % ICL primary; M19 LoCuSS; C18 SPT; brackets ICL 0 / 0.40, IMF
x1.5 / x1.78, K18 reported) exactly as K2S1. Footings canonical a0 9.3603e-11 and alt 1.132e-10, h 0.672 / 0.686.
Keys: ESH1 HSC H-Z L_out, L_anc, shape A (H-A reported); CAG2 LoCuSS / CCCP / CLASH / XXL; CAG5 SPT x HST, eFEDS 2e14 and 5e13;
X-COP (|mean| <= 0.05 and rms <= 0.10) at its measured f*; all 15 KiDS keys incl. row 20 (G-OUT-M3 at the stack median f* and at
the M3 tercile f*); groups; SPARC byte-identical (sorted JSON). Graders read only (ESH1, CAG2, CAG5, the record ZN1/ZN4 grader via
CAG3's driver text with SBC1's A2 c_f table path); record jobs at constant f* on a grid, interpolated in log(1 + f*) as K2S1.

## 4. Words (per reading; lane word = R2 reading, M1, measured stars)
Per-key words and BREAKS / STRAINS exactly as K2S1 (`k2s1_grade.py` all_words / sample_word / kids_word, base = the record law at
the same stars). Lane-level:
- **CLOSES**: no BREAKS, no STRAINS, HSC L_out and L_anc PASS, row 20 passes at both readings.
- **BREAKS <keys>**: any base-passing key fails.
- **PARTLY**: neither, and at least one of: HSC L_out moves toward 0 by >= 0.03 dex against the record at the same stars (all four
  canonical/alt x h cells); row 20 median Z moves toward 0 by >= 1.0 in every cell; a base-failing key becomes PASSES.
- **DOES NOT CLOSE**: none of the above.
- **NO VERDICT**: any known-answer check fails, or MUTATE does not bite when the change is >= 0.002 dex.
- **[FRAGILE]**: any variant (P24, UP, DN, CL) or star bracket changes the lane word or the BREAKS set.

## 5. Known-answer checks (all must pass for a verdict)
- KA1: GLC3_SRC in mode "off" equals the record's `_gc2_ext` on every ESH1 cluster (max |d| 0) and reproduces ESH1 base
  +0.2392 (f* 0.034, canonical, h 0.672; |d| <= 1e-6).
- KA2: CAG2 LoCuSS L_S at f* 0.034 in mode "off" equals `cag2_results.json`; SBC1 base at measured stars reproduced (|d| <= 1e-4,
  H, LoCuSS, CCCP, CLASH, XXL, SPT, eFEDS 2e14).
- KA3: record-grader job "off" at f* 0.034 equals SBC1's BASE_0.034 cache (max |dZ| <= 0.005, X-COP mean +0.013 within 0.001).
- KA4: the outskirts model reproduces each source's quoted value: K26 G200 at its anchor (|d| <= 1e-6); X-COP median G(1.5) at
  its anchor (|d| <= 1e-6; per-cluster rms reported); P24 variant reproduces P24's G200 at both anchors (|d| <= 1e-6). Reported
  (no gate): P24's f500 / f200 at K26's mass vs K26; the primary model's (gas + stars)/baryon share at 3 R200c for the group
  anchor vs H25's closure; the record's own G(1.5) vs X-COP's.
- KA5: SPARC byte-identical and groups Z identical between mode "off" and every model job (groups and SPARC do not read the gas).

## 6. Hand estimate (before any graded number)
The model lifts gas beyond R500 most for groups (G at R200c 1.96 vs the record's ~1.5) and hardly at X-COP mass. ESH1 clusters
sit at log M500 ~14.3-14.6, so their gas inside R2 rises by only ~5-8 %. R2 reading, measured stars: HSC L_out +0.152 -> about
+0.12 (STILL FAILS); row 20 stays over 2 but drops by ~0.5-1; X-COP moves < 0.01; no BREAKS. Lane word: DOES NOT CLOSE or PARTLY
(borderline at the 0.03 line). K2 reading: still BREAKS X-COP and G-OUT-all (more gas lifts every cluster). P24 variant lifts
clusters too (P24 gives G200 ~2 at all masses), so it may lower X-COP toward the line: possible FRAGILE.

## 7. Outputs
`glc3_outskirts.py` -> outskirts table and KA4; `glc3_record.py` -> record-grader jobs (cache_jobs/); `glc3_grade.py` -> keys,
words, checks, MUTATE; `RESULT.md` verdict first. Downloads only in `_external_data/glc3/` (< 30 MB). One light process.
