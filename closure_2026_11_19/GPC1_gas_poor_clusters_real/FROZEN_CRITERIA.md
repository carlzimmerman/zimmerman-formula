# GPC1 FROZEN CRITERIA: are the eRASS1 x HSC clusters truly gas-poor, or is eRASS1 MGAS500 underestimated at low counts?

Frozen 2026-11-19, before any gas comparison was computed or graded. kappa = 1/2 and X FITTED. Cold dark energy is a gravitating
field component, never a particle. Not theory closed. Nothing is committed; the scorecard and `project_apeiron` are untouched.

## What is known before freezing (the lane is NOT blind)
- ESH1 / CAG4: form B reads +0.22 to +0.25 dex low on eRASS1 x HSC (Okabe 2025); catalogue MGAS500 / M500_WL median 0.076
  (at catalogue R500), 0.082 at r500,WL (CAG2 A4). ESH1 median M500_WL 3.1e14 M_sun.
- CAG2 A3 D1 (bright clusters): deep / eRASS1 gas at the same radius, median +0.015 (LoCuSS, 15) and -0.007 dex (CCCP, 17).
- CAG1: eROSITA 0.5-2 keV flux about 15 % below Chandra (Bulbul+24) -> gas about 7 % low; record ACCEPT inner shells 1.034 (N 51).
- Step 1 (catalogue only, `gpc1_characterise.out`, run before freezing): ESH1's 63 clusters have median CTS500 51 (16-84: 33-99),
  EXT_LIKE 13, catalogue M500 3.2e14, z 0.28; the 24 unique bright cross-check clusters have CTS500 298 (96-2178), EXT_LIKE 69,
  M500 9.2e14. 81 % of ESH1's clusters have fewer counts than the faintest cross-checked cluster. The cross-check does not reach them.
- Bulbul+24 method (read from the arXiv HTML of 2402.08452, not via a summariser): MGAS500 = integral of the MBProj2D best-fit
  Vikhlinin-type density (6 free parameters, gamma 3, no second beta) inside R500; R500 from the WL-calibrated count-rate M500
  (median of a per-cluster PDF forced to the predicted distribution); constant temperature, Z 0.3; 83 % of clusters < 100 counts;
  "number density measurements at large radii" not possible, the profile there is extrapolated. Bulbul+24 found eRASS1 vs eFEDS
  L(300 kpc) slope 1.01 +- 0.1, no offset, with a few low-L eRASS1 clusters higher (unresolved AGN).
- **Disclosure:** while checking that cross-matching was feasible I printed, for the eFEDS and XXL matches, the raw catalogue gas
  numbers side by side (different radii, units not aligned, no statistic computed). I did not compute any ratio or median. This
  is a leak of order-of-magnitude impressions; the rules below were not tuned to it.
- Match inventory (counts only): eFEDS (Bahar+22 table 2) 65 matched at 1.5' and |dz| <= 0.03, 58 with gas on both sides
  (5 deep upper limits), 57 of the 58 with CTS500 < 100. XXL-100-GC 11 matched at 2', 8 with gas on both sides, 6 with CTS500 < 100.

## Deep comparison samples (cross-match list)
| id | source | depth / instrument | gas radius | match |
|---|---|---|---|---|
| D-eF | eFEDS, Bahar et al. 2022 (VizieR J/A+A/661/A7 table 2), Mgas500 [1e12], R500 [arcmin] | eROSITA, about 15x eRASS1 exposure (Texp ~1100 s vs EXP ~80 s): isolates depth / low-count effects at fixed instrument | R500 (arcmin -> kpc at their z, flat LCDM H0 70, Om 0.3) | 1.5', abs(dz) <= 0.03 |
| D-XXL | XXL-100-GC (VizieR IX/49/xxl100gc; Eckert+16 gas), Mgas500 [1e13] in r500,MT [Mpc] | XMM deep pointings | r500,MT | 2.0', abs(dz) <= 0.03 |
| D-ACC | record F1 C3d stored per-cluster ACCEPT/eRASS1 same-shell ratios (Chandra), re-matched to eRASS1 for CTS500 by F1's rule | Chandra | ACCEPT shells to min(r_out, R500_eRASS1), r_out >= 0.3 R500 | F1: 3', abs(dz) <= 0.03 |
| KA | CAG2 S1 LoCuSS + S2 CCCP (bright) | Chandra / XMM | r500,WL | CAG2's D1 rule |
Not used: MCXC (no gas mass), CHEX-MATE (no public per-cluster gas table found within budget), Lovisari+20 Planck ESZ (massive;
no coordinates in the gas table; the bright end is already covered by KA). These are NOT EVALUABLE here.

## Statistic
- Per cluster Delta_i = log10(M_gas,deep / M_gas,eRASS1) at the same radius. The eRASS1 MGAS500 (x 10^0.005, as CAG2 D1) is moved
  from the eRASS1 R500 to the deep sample's radius with the record's gas shape (beta 2/3, r_c 0.15 R500, X-COP tail beyond R500),
  exactly as CAG2 D1. D-ACC uses F1's stored same-shell ratio unchanged.
- **LOW subset = CTS500 < 100** (the ESH1 regime: ESH1's 84th percentile is 99; the bright set's minimum is 96).
- Primary: Delta_LOW = median of Delta_i over the pooled LOW clusters of D-eF + D-XXL + D-ACC; sigma by bootstrap (2000, seed 19);
  Z = Delta / sigma. Each sample also reported alone.
- Trends: OLS slope of Delta_i on log10 CTS500, log10 M500cat, z, log10 EXT_LIKE over all pooled matched clusters (bootstrap Z);
  a trend is called at abs(Z) > 3. If the counts trend is called, its prediction at ESH1's median CTS500 (51) replaces Delta_LOW
  as the correction.

## Words (question A: is MGAS500 biased low in the ESH1 regime?)
- n_LOW < 10, or sigma(Delta_LOW) > 0.04: **NO VERDICT** (no power to see a 0.1 dex bias).
- Delta_LOW >= +0.05 and Z >= 3 (or the called counts trend predicts >= +0.05 at CTS500 51 with Z >= 3): **GAS UNDERESTIMATED**.
- Delta_LOW < +0.05 and Delta_LOW + 2 sigma < +0.10: **GAS-POOR REAL** (the measured gas is not biased low by enough to matter; a
  >= 0.1 dex fix, half of the gap, is excluded at 2 sigma).
- Otherwise: **NO VERDICT**.
- **FRAGILE** if any of these brackets flips the word: match 1.0' and abs(dz) <= 0.02; deep upper limits included at their limit;
  aperture move with M_gas ~ r^1.3 instead of the record shape; sum-ratio instead of median; D-eF alone; drop D-ACC; LOW = CTS500 < 60.

## Question B (qualifies GAS-POOR REAL; no separate word): is f_gas ~ 0.08 at M500_WL ~ 3.1e14 normal with lensing masses?
- D_lit = log10(f_lit(3.1e14, z 0.28) / 0.082) for WL-calibrated relations that cover this mass: Akino+22 HSC-XXL (Mg E(z) [1e12]
  = exp(1.95) (M E(z)/1e14)^1.29), Chiu+18 SPT (5.69e13 (M/4.8e14)^1.33 ((1+z)/1.6)^-0.15), Eckert+16 XXL (0.055 (M/1e14)^0.21),
  and this lane's eFEDS deep gas over Chiu+22 WL-calibrated M500 (VizieR J/A+A/661/A11, logM500 R0.2B, h -> 0.7) for eFEDS clusters
  with 2e14 <= M500 <= 5e14 (median). Mulroy+19 LoCuSS (shallow slope 0.77, fitted on 4-15e14) is an extrapolation: bracket only.
- NORMAL if the median D_lit <= +0.10; BELOW LITERATURE if >= +0.15; in between AMBIGUOUS.

## Hand estimate (written before computing)
- Bulbul's eFEDS luminosity check (no offset, low-L eRASS1 sometimes higher) and gas ~ sqrt(L): Delta_LOW about -0.02 +- 0.04;
  D-XXL about 0 +- 0.1 (6-8 clusters); D-ACC about +0.01 (bright-ish). Expected word: GAS-POOR REAL, not FRAGILE.
- Question B by hand: Akino +0.09, Chiu18 +0.11, Eckert16 -0.07, Mulroy extrapolated +0.25: median about +0.09 -> NORMAL (low side).

## Known-answer check (must pass, else the word is NOT EVALUABLE)
- KA1: this lane's code reproduces CAG2 D1 on the bright clusters: medians +0.015 (S1) and -0.007 (S2) within 0.005 dex.
- KA2 (units): median R500_eFEDS(kpc) / R500_eRASS1 within 0.75-1.33, and median Mgas_eFEDS / MGAS500 within 0.3-3 (catches a
  factor-10 unit error only).
- KA3: re-matching F1's stored ACCEPT names finds >= 45 of its 51 clusters.

## MUTATE (must bite)
- Deep gas permuted among matched clusters within each sample (seed 7): the rms of Delta_i must grow by > 0.10 dex, and the
  pooled Delta_LOW must move or its scatter grow (reported). If rms does not grow by > 0.10 the comparison has no per-cluster
  information: word NOT EVALUABLE.

## Re-grade of ESH1's level (both footings, reusing ESH1 code read-only as CAG1 does)
- ESH1 H-Z combined L_out with eRASS1 gas x 10^Delta (Delta = the question-A correction, central and +-1 sigma), f* 0.034 and
  0.0615, h 0.672 and 0.686, canonical (a0 9.3603e-11) and alt (1.132e-10) footings; ESH1's word function. If question A reads
  GAS-POOR REAL the re-grade is reported only and changes no record word. LCDM-cat is unaffected (no gas input).
- Also reported only: CAG1's joint supported set (gas x 1.091 / 1.012, K18 stars) on top of this lane's correction.

## Amendments
Logged in AMENDMENTS.md before the result they affect.
