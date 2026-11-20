# GPC1: GAS-POOR REAL [FRAGILE, a power flip only]. eRASS1 MGAS500 is not underestimated at low counts. At the same radius, gas measured on deeper data is 0.047 +- 0.031 dex LOWER than the catalogue value, not higher (65 clusters with < 100 counts). For f_gas about 0.08 at M500_WL 3.1e14, the lensing-mass literature brackets this value (0.070-0.106), so it is normal. ESH1's level gap stays, and grows slightly to +0.30 dex (STILL FAILS, both footings).

Criteria: `FROZEN_CRITERIA.md`, frozen before any gas comparison (sha256 and UTC time in `FROZEN_SHA256.txt`; re-checked OK).

The lane is **not blind**:
- ESH1 / CAG1 / CAG2 / CAG4 were known.
- While checking feasibility I saw raw eFEDS and XXL gas numbers side by side. That was disclosed in the frozen file, and no statistic was computed before freezing.

Amendments: `AMENDMENTS.md`. A1-A3 are all POST HOC and reported only; none changes a word.

kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. Nothing is committed; the scorecard and `project_apeiron` are untouched.

## Question A: is MGAS500 biased low where the bright cross-check does not reach?
The statistic is Delta = log10(M_gas,deep / M_gas,eRASS1) at the deep sample's radius. The eRASS1 gas is moved from the catalogue R500 with the record's shape, as in CAG2 D1. Errors are bootstrap.

| sample | deep data | n (CTS500 < 100) | median Delta, all | median Delta, LOW | median CTS500 / M500cat / z |
|---|---|---|---|---|---|
| D-eF eFEDS (Bahar+22) | eROSITA, about 15x the eRASS1 exposure (median 1210 s against 82 s) | 58 (57) | -0.048 +- 0.033 | -0.049 +- 0.036 | 35 / 2.65e14 / 0.32 |
| D-XXL XXL-100-GC (Eckert+16 gas) | XMM | 8 (6) | +0.011 +- 0.088 | +0.011 +- 0.134 | 45 / 1.67e14 / 0.28 |
| D-ACC record F1 C3d (ACCEPT shells) | Chandra | 51 (2) | +0.014 +- 0.023 | +0.110 +- 0.028 | 572 / 9.3e14 / 0.23 |
| **pooled LOW (primary)** | | **65** | | **-0.047 +- 0.031 (Z -1.5); upper 2 sigma +0.015** | |
| KA: CAG2 bright (LoCuSS / CCCP) | Chandra / XMM | 15 / 17 | +0.015 / -0.007 | | about 300 counts / 9e14 |

- **Frozen word: GAS-POOR REAL.** Delta_LOW is below +0.05, and its 2 sigma upper end (+0.015) excludes a gas fix of 0.1 dex or more, which is half of the gap.
- **Trends**, none called:
  - CTS500: -0.031 +- 0.033 (Z -0.9)
  - M500cat: -0.010 +- 0.073
  - z: +0.23 +- 0.15 (Z +1.5)
  - EXT_LIKE: -0.011 +- 0.035
- **The sign is the opposite of what the gas-underestimate hypothesis needs.** At low counts eRASS1 reads slightly high against deeper eROSITA data. That fits Bulbul+24's note that unresolved AGN boost some faint eRASS1 sources.
- **Brackets.** Each of these keeps GAS-POOR REAL, at -0.044 to -0.060:
  - match 1.0' and |dz| <= 0.02
  - deep upper limits included at their limit
  - aperture M ~ r^1.3
  - sum ratio
  - D-eF alone
  - dropping D-ACC

  **The one FRAGILE flip:** LOW = CTS500 < 60 gives -0.034 +- 0.042. That is NO VERDICT, but only through the frozen power rule (sigma > 0.04); the value is still on the high side (A2).
- **POST HOC (A3): 20 of ESH1's own 63 graded clusters lie in eFEDS.** For them, deep / eRASS1 gas is **-0.092 +- 0.041** (sum ratio -0.143). So on exactly these clusters the catalogue gas is, if anything, too high.

## Question B: is f_gas about 0.08 normal at M500_WL 3.1e14 (z 0.28)?
| WL-calibrated relation | f_gas(3.1e14) | D = log10(f / 0.082) |
|---|---|---|
| Akino+22 HSC-XXL (Mg E(z) = e^1.95 (M E(z)/1e14)^1.29, 1e12) | 0.102 | +0.093 |
| Chiu+18 SPT x Chandra (5.69e13 (M/4.8e14)^1.33 ((1+z)/1.6)^-0.15) | 0.106 | +0.112 |
| Eckert+16 XXL (0.055 (M/1e14)^0.21) | 0.070 | -0.070 |
| this lane: eFEDS deep gas / Chiu+22 WL-calibrated M500, 2-5e14 (n 107) | 0.070 +- 0.003 | -0.067 |
| median | | **+0.013 -> NORMAL** |
| Mulroy+19 LoCuSS, extrapolated below its 4-15e14 range (bracket) | 0.155 | +0.276 |

ESH1's 0.082 sits in the middle of the lensing-calibrated literature at this mass. The relations that run above it (Akino, Chiu18) use XMM / Chandra gas. eROSITA fluxes are about 15 % below Chandra (Bulbul+24), which is about 0.03 dex in gas; CAG1's G1 already carries that.

Two more readings support "gas-poor is real" here:
- The eRASS1 catalogue's own FGAS500 against its count-rate M500 rises with mass: 0.079 for ESH1's clusters against 0.098 for the bright set (`gpc1_characterise.out`).
- So does every lensing-calibrated relation except Mulroy's narrow-range fit.

## Re-grade of ESH1's level (H-Z combined L_out, 1.9-3.05 h70^-1 Mpc; ESH1's chain and word function, read-only)
| case (gas x 1.012 x 10^Delta) | canonical = alt, f* 0.034, h 0.672 / 0.686 | f* 0.0615, h 0.672 / 0.686 | word |
|---|---|---|---|
| ESH1 base (Delta 0) | +0.239 / +0.252 | +0.225 / +0.238 | STILL FAILS (reproduces ESH1 within 0.0003) |
| **Delta central -0.047** | **+0.297 / +0.309** | **+0.283 / +0.295** | **STILL FAILS** |
| Delta +2 sigma (+0.015) | +0.220 / +0.233 | +0.207 / +0.219 | STILL FAILS |
| (reported) CAG1 joint (gas x 1.091, K18 stars) | +0.133 | | STILL FAILS |
| (reported) CAG1 joint + Delta central | +0.180 | | STILL FAILS |

sigma_L is 0.028 throughout. The canonical (a0 9.3603e-11) and alt (1.132e-10) footings are identical: max difference 0, because the footing does not enter the cluster "fs" path. Because the word is GAS-POOR REAL, the re-grade changes no record word. LCDM-cat has no gas input and is unaffected.

## What this means
- The gas-input escape for the eRASS1 x HSC level gap is closed from the measurement side. Deeper eROSITA data on the same clusters (20 of them ESH1's own), plus XMM and Chandra, do not find more gas.
- The red-team items that remain open are on the theory side, consistent with CAG2's reading. Form B's cold share is tied to the retained baryons, and at about 3e14 these really are about 0.08 of the lensing mass.
- These items belong to CAG3 and later lanes. They are not a data-input problem.
- The only data-side item still standing is the cross-instrument flux calibration (CAG1 G1, at most +0.04 dex). It is about one fifth of the gap.

## Method facts (Bulbul+24, arXiv 2402.08452, read directly from the arXiv HTML)
- MGAS500 integrates the MBProj2D best-fit density inside R500. The density is a Vikhlinin-06 form without the second beta: n0, r_c, alpha, beta, r_s and epsilon free, gamma 3.
- R500 comes from the WL-calibrated count-rate M500, taken as the median of a per-cluster PDF forced to follow the predicted distribution.
- The temperature is constant across the cluster and Z is 0.3. 8599 clusters have only a lower limit on kT.
- 83 % of clusters have fewer than 100 counts.
- The outer profile is extrapolated ("shallow nature of the survey does not allow us to make number density measurements at large radii").
- No density prior is stated in the paper. The question this raises, whether a prior or extrapolation pulls the gas low at low counts, is answered empirically by D-eF: no such pull, at 2 sigma below +0.015 dex.

## Checks
| check | result |
|---|---|
| KA1: CAG2 D1 reproduced on the bright clusters | S1 +0.0151 (n 15) vs +0.015; S2 -0.0068 (n 17) vs -0.007: PASS |
| KA2: units | median R500_eFEDS / R500_eRASS1 0.981; median gas ratio 0.895: PASS |
| KA3: ACCEPT names re-matched | 51 of 51: PASS |
| KA-R: re-grade base vs ESH1 stored L_out | within 0.0003: PASS |
| **MUTATE** (deep gas permuted within each sample, seed 7) | D-eF rms 0.275 -> 0.734, D-XXL 0.249 -> 0.957; primary sigma 0.031 -> 0.092; word -> NO VERDICT; spurious M / z trends appear: **BITES** |
| Hand estimate | predicted Delta_LOW -0.02 +- 0.04, found -0.047 +- 0.031; predicted Q-B median about +0.09, found +0.013 (the eFEDS / Chiu22 entry, not in the hand estimate, pulled it down); predicted word GAS-POOR REAL, found it |

## Limits
1. **D-eF is the same instrument as eRASS1.**
   - It tests depth, low counts, extrapolation and AGN blending, not the eROSITA absolute calibration.
   - The calibration is CAG1's G1, about 15 % in flux, so +0.03 to +0.04 dex in gas.
   - Bahar+22 also fits a Vikhlinin-type density (table 1). A model shared between the two analyses would not show up here.
2. **The non-eROSITA LOW samples are small.** XXL has 6 clusters at +0.01 +- 0.13; ACCEPT LOW has 2. The independent-instrument test in the ESH1 regime is weak on its own.
3. **Per-cluster scatter is large** (rms 0.28 dex in D-eF). The median is robust, and individual clusters are not.
4. **Aperture.** Gas is moved between radii with the record's shape. A different exponent (r^1.3) changes nothing (< 0.001).
5. **Question B mixes radii.** Literature f_gas is quoted at each paper's own r500, while ESH1's 0.082 is at r500,WL. Its spread (0.070-0.106) is the honest range. Mulroy+19 is an extrapolation.
6. **Not used, NOT EVALUABLE:** MCXC (no gas mass), CHEX-MATE (no public per-cluster gas table found within budget), Lovisari+20 (massive; no coordinates in the gas table).
7. **Bulbul+24 was read from the arXiv HTML** (direct text, not a summariser). The Akino+22, Chiu+18, Mulroy+19 and Eckert+16 numbers were read from the arXiv TeX sources.

## Run (from this folder; 5.5 MB downloaded to `_external_data/gpc1/`: 4 VizieR tables, Bulbul+24 HTML, 2 arXiv sources)
```
python3 -I gpc1_characterise.py                                                     # 1 s   -> gpc1_characterise.json/.out (step 1, before freezing)
python3 -I gpc1_compare.py ../../_external_data/gpc1 ../../_external_data/cag2 ../../../_external_data/cfg686_inputs/accept            # 1.7 s -> gpc1_compare.json/.out
python3 -I gpc1_compare.py ../../_external_data/gpc1 ../../_external_data/cag2 ../../../_external_data/cfg686_inputs/accept --mutate   # 1 s   -> gpc1_compare_MUTATE.*
python3 -I gpc1_regrade.py                                                          # 34 s  -> gpc1_regrade.json/.out (execs ESH1's grader read-only)
python3 -I gpc1_esh1_subset.py                                                      # <1 s  -> gpc1_esh1_subset.out (A3, post hoc)
```
Peak RSS was 0.19 GB, in one single-threaded process.

Downloads into `_external_data/gpc1/`:
- `bahar22_table1.tsv` and `bahar22_table2.tsv` (VizieR J/A+A/661/A7)
- `chiu22_tablec1.tsv` (J/A+A/661/A11)
- `xxl100gc.tsv` (IX/49)
- `bulbul24_2402.08452.html`
- `src_2111.10080` (Akino+22) and `src_1711.00917` (Chiu+18)

VizieR was reached via the vizier.cfa.harvard.edu mirror.
