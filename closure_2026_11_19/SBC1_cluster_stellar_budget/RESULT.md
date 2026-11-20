# SBC1: measured stellar masses in place of the record's f*. Frozen word: PARTLY [FRAGILE: IMF x 1.78 -> BREAKS G-OUT-all]. Measured stars remove 0.088 dex of the eRASS1 x HSC gap: +0.239 becomes +0.152 +- 0.028, which still fails. They break nothing at the primary rule, and LoCuSS, CCCP, CLASH and SPT still pass. Read at the stack median, the KiDS keys all pass, row 20 included. Read at the heavy tercile's own stellar share, row 20 stays just over the line.

Criteria: `FROZEN_CRITERIA.md`, frozen before any stellar mass was extracted here and before any model-vs-data number (sha256 and UTC time in `FROZEN_SHA256.txt`; re-checked identical at the end).
Amendments: `AMENDMENTS.md`, all logged before the results they touch:
- A1: the record-grader f* grid gains 0.0615, 0.60 and 0.80.
- A2: every job reads the record's fs0.034 c_f table. It is identical to the fs0.0615 table.
- A3: X-COP stellar facts, data only.

The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. The scorecard, row 20 and `project_apeiron` are untouched. No rule is adopted. Nothing is committed and nothing was downloaded: every source was already on disk.

## Verdict
- **Headline, the eRASS1 x HSC level (ESH1 H-Z combined, 1.9-3.05 Mpc).** With per-cluster Akino+22 stars plus a 7 % ICL term (median f* = M*/M_gas 0.23, 16-84 % 0.16-0.36), L_out moves from +0.239 to **+0.152 +- 0.028 (Z +5.5), STILL FAILS**. The reduction is 0.088 dex, so the word is **PARTLY**.
  - At h 0.686 it is +0.165.
  - The canonical and alt footings are identical, as in ESH1.
  - Kravtsov+18 stars give +0.166, which reproduces CAG1's +0.073 effect.
  - Of the brackets, only the IMF moves the gap below 0.12 dex: Salpeter-like stars (x 1.5 / x 1.78) give +0.107 / +0.085. Those are still over 2 sigma.
  - Adding CAG1's G1 gas normalisation to the measured stars gives +0.120 (reported only).
- **Breaks: none at the primary rule.** FRAGILE: at IMF x 1.78, KiDS G-OUT-all overshoots (Z -2.03, form B above the data). That is the only bracket that adds a break.
- **The record's f* is the outlier.** Every measured catalogue puts M*/M_gas at 3-10 times the record's 0.034 / 0.0615:

  | sample | measured median f* |
  |---|---|
  | massive clusters (LoCuSS, CCCP, CLASH, SPT, X-COP) | 0.09-0.14 |
  | eRASS1 / KiDS clusters | 0.23-0.32 |
  | XXL groups | 0.38 |

  - The 0.034 is a 0.5 Mpc-cylinder census without ICL.
  - The 0.0615 is from the X-COP stellar files. On the four X-COP clusters that Kravtsov+18 also measured, those files hold 1.4-2.8 times fewer stars.
- **What measured stars do across the record** (primary rule; full numbers below):
  - **The massive per-cluster samples still pass, now from slightly above.** LoCuSS -0.022, CCCP -0.022, CLASH -0.041, SPT -0.018. Each is within 2 sigma.
  - **XXL moves from NO VERDICT to PASSES** (-0.025 +- 0.046).
  - **eFEDS groups still fail** (+0.28 at 2e14, +0.41 at 5e13).
  - **X-COP is unchanged in practice** (mean -0.011, line 0.05).
  - **Groups and SPARC do not move**, because the groups key does not take f*.
  - **The KiDS keys improve sharply**, because the KiDS clusters are the most gas-poor and so gain the most stars.

## Table (canonical; footings identical everywhere; h 0.672 / 0.686)
| key | base (record f* 0.034) | measured stars, primary | word: base -> measured | brackets that change the word |
|---|---|---|---|---|
| **H: eRASS1 x HSC L_out** | +0.239 / +0.252 STILL FAILS | **+0.152 / +0.165 +- 0.028** STILL FAILS | **PARTLY** | none for the headline (IMF x 1.5 / 1.78 reach +0.107 / +0.085, NO VERDICT over 2) |
| LoCuSS L_S (41; Mulroy L_K x 0.75) | +0.016 / +0.029 PASSES | -0.022 / -0.008 +- 0.015 | PASSES | ICL 0.40, IMF, Upsilon_K 0.95: NO VERDICT over 2 (-0.034 to -0.057) |
| CCCP L_S (50; A22c) | +0.015 / +0.029 PASSES | -0.022 / -0.009 +- 0.018 | PASSES | ICL 0.40, IMF: NO VERDICT over 2 (-0.037 to -0.058) |
| CLASH L_S (19; A22c, r2500) | -0.012 / +0.002 PASSES | -0.041 / -0.026 +- 0.023 | PASSES | ICL 0.40, IMF: NO VERDICT over 2 (-0.052 to -0.068) |
| XXL L_S (42; A22c) | +0.096 NO VERDICT | -0.025 / -0.012 +- 0.046 | -> PASSES | IMF x 1.78: NO VERDICT over 2 (-0.108) |
| SPT x HST L_S (13; Chiu+18 M* x 1.07) | +0.008 / +0.028 PASSES | -0.018 / +0.002 +- 0.070 | PASSES | none |
| eFEDS 2e14, z 0.35 (relation) | +0.43 to +0.45 STILL FAILS | +0.282 / +0.294 +- 0.069 | STILL FAILS | IMF x 1.78: +0.184, still fails |
| eFEDS 5e13 | +0.64 to +0.67 NO VERDICT (no power) | +0.405 / +0.417 +- 0.115 | STILL FAILS | |
| KiDS G-OUT-M3 (row 20), Z | +4.41 / +4.07 | **+1.49 / +1.30** at f* 0.323 (stack median) | passes at the frozen reading | **heavy-tercile f* 0.222: +2.51 / +2.27 (over 2)** |
| KiDS G-OUT-Mall / G-MID-T3, Z | +3.36 / +2.17 (+2.54) | +1.19 / +0.41 (+0.85) | pass | |
| KiDS G-OUT-all, Z | +0.82 / +0.81 | -0.72 / -0.71 | pass | **IMF x 1.78 (f* 0.575): -2.03 -> BREAKS** (also with the light-tercile f* 0.577) |
| KiDS G-IN-all / G-IN-Mall, Z | -0.49 / -0.50 | -0.87 / -1.10 | pass | |
| X-COP mean / rms | +0.013 / 0.075 | -0.011 / 0.074 at f* 0.121 | pass | |
| groups Z | +1.62 | +1.62 (independent of f* from 0.034 to 0.80) | pass | |
| SPARC | | grader output identical at every f* | | |

KiDS at the frozen reading: 0 of 60 key cells over |Z| 2 (15 keys x 2 h x 2 footings), against 3 failing keys at base (G-OUT-M3, G-OUT-Mall, G-MID-T3, at both h; 12 cells).

Same rules, other models (reported):
- LCDM's same-rules baryon-fraction test, given the same measured stars, overshoots the massive samples: LoCuSS -0.049 (Z -3.1), CCCP -0.050 (Z -2.7) at h 0.672.
- Newton on baryons still fails by +0.79 to +0.86.

## IMF and stellar-mass definitions
| source | IMF | what it counts | used as |
|---|---|---|---|
| record f* 0.034 (CFG922 A1) | Chabrier (provisional in CFG922) | KiDS LePhare BCG + members inside a 0.5 Mpc cylinder / gas in the same cylinder; no ICL | base |
| record f* 0.0615 (X-COP `*_mstar.fits`) | not stated in the files | M*(<R500) / M_gas(<R500); ICL unknown | base; X-COP bracket |
| Akino+22 HSC-XXL (A22) | Chabrier (Salpeter quoted as x ~1.5) | BCG + satellites, cmodel, within r500,WL; no ICL; WL-calibrated true M500 | primary relation (+ f_ICL 0.07; bracket 0 / 0.40) |
| Kravtsov+18 (K18) | Chabrier | BCG with extrapolated envelope (ICL) + satellites inside R500; X-ray M500 | bracket; X-COP direct for 4 clusters |
| Chiu+18 SPT (C18) | Chabrier | BCG + satellites inside R500 (Le Phare); no ICL | SPT per cluster (+ f_ICL) |
| Mulroy+19 LoCuSS | none (K-band luminosity) | member galaxies inside r500,WL; no ICL | M* = 0.75 L_K (bracket 0.60 / 0.95) |

The record's own IMF is Chabrier where stated. So the primary run compares like with like. A Salpeter-like normalisation is a bracket: x 1.5 or x 1.78, that is +0.18 or +0.25 dex.

## Checks
| check | result |
|---|---|
| KA1: ESH1 base, and the K18 effect against CAG1's S1 | base +0.2392 vs +0.2392; Delta +0.0730 vs +0.073: PASS |
| KA2: CAG2 LoCuSS base, and CAG2's own stars bracket | +0.0158 vs +0.0158; -0.0215 vs -0.0215: PASS |
| KA3: CAG5 SPT base | +0.0075 vs +0.0075: PASS |
| KA4: record grader at f* 0.034 and 0.0615 vs CAG3's cache | max abs dZ 0, X-COP mean max abs d 0: PASS |
| KA5: A22 transcription | M* E(z) = 2.138e12 at 1e14; M*/M_g = 0.304: PASS |
| KF: footings | canonical = alt on H, the samples and KiDS (cluster path "fs" mode takes no a0) |
| **MUTATE (every stellar mass x 10)** | H +0.152 -> -0.304 (moves -0.456); LoCuSS -0.022 -> -0.303 (moves -0.28): **BITES** |
| Hand estimate | H predicted +0.16 (found +0.152), PARTLY: correct. LoCuSS predicted to STRAIN at -0.04, found -0.022 (Z -1.4, PASSES): the measured L_K stars were lower than I guessed. I did not predict that KiDS row 20 would clear at the median f*. |

## Limits
1. **The record grader takes a single f\* for all clusters.** Each KiDS key is read at the X7 stack's median A22c f* (0.323). Per-cluster f* falls with gas mass: the light / middle / heavy gas terciles have f* 0.58 / 0.32 / 0.22.
   - Row 20 (G-OUT-M3) is the heavy tercile. At its own f* it reads Z +2.51 / +2.27: still over 2, but down from +4.41 / +4.07.
   - So "row 20 clears" holds only at the frozen median reading. The more faithful per-tercile reading leaves it narrowly failing.
   - A per-cluster f* injection inside the grader was not built.
2. **Stars follow the gas** (Mb = Mg (1 + f*), constant with radius), as in the record (CFG408 / X71). Real stars are more concentrated than the gas. Beyond R500 this overstates stars at a given f*, which mostly affects the outer bands.
3. **Mass arguments are partly circular.**
   - CCCP's relation stars use the lensing M500. CLASH uses Umetsu's lensing M500.
   - The eRASS1 and KiDS clusters use catalogue M500, which is WL-calibrated.
   - Stars scale as M^0.85, so a 10 % mass error moves L by about 0.003 dex.
4. **Some values are recalled, not read from a downloaded source.** Upsilon_K = 0.75 (Chabrier, old populations) and the ICL bracket are recalled from the literature: Montes & Trujillo 2018, Zhang et al. 2024 DES Y6. They are provisional.
   - A22's own estimate (BCG + ICL within 100 kpc is 1.3-1.4 x cmodel) sets the central 0.07.
   - The 0.40 end is generous. It is the bracket that strains LoCuSS / CCCP / CLASH (NO VERDICT, over 2, by -0.04 to -0.05).
5. **No CCCP or CLASH per-cluster stellar catalogue is on disk.** Those two samples use the A22 relation.
   - LoCuSS uses luminosities, not stellar masses.
   - Gonzalez+13 enters only inside K18's 21-cluster relation. Chiu+18 says G13 needs x 0.76 to reach Chabrier, while K18 finds no offset at 50 kpc.
6. **The relations carry intrinsic scatter** (A22: 0.23 dex in M*). Applied per cluster without scatter, they set the mean level, not per-cluster truth.
7. **The headline gap that remains (+0.15) is the gas-to-lensing-mass deficit** that CAG1, CAG2 and CAG5 already located. Stars close about a third of it at the primary rule and up to two-thirds at a Salpeter normalisation. The gas side (G1) is separate.

## Run (from this folder; nothing downloaded; one process at a time)
```
python3 -I sbc1_stars.py                                                     # 0.2 s  -> sbc1_stars.json, sbc1_stars.out (data only)
python3 -I sbc1_record.py 0.034 0.0615 0.10 0.15 0.20 0.30 0.45 0.60 0.80   # 5 min 34 s (9 serial grader jobs, 36-39 s each) -> cache_jobs/, record_run.log
python3 -I sbc1_grade.py                                                     # 52 s   -> sbc1_results.json, sbc1.out
python3 -I sbc1_grade.py --mutate                                            # 28 s   -> sbc1_results_MUTATE.json, sbc1_MUTATE.out
```
Read only:
- ESH1's `esh1_grade.py`, CAG2's `cag2_grade.py` and CAG5's `cag5_grade.py`, each exec'd up to its read-out.
- CAG3's `cag3_kids.py` driver and `cag3_rules.py`, the record's ZN1 / ZN4 grader, and the CE1 c_f table.
- X-COP files in `real_research/data/xcop/`, X7's per-cluster npz, and `_external_data/cag1` and `cag5` texts.
