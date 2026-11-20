# K2S1: K2 (NOT ADOPTED) with measured stars. Frozen word: BREAKS KiDS G-OUT-all, X-COP [STRAINS LoCuSS, CCCP, CLASH] [FRAGILE: the ICL 0.40 and IMF brackets add more breaks; none removes one]

The eRASS1 x HSC gap closes (L_out +0.042 / +0.055, PASSES) and row 20 clears at both readings. But the same move overshoots the gas-rich clusters:
- X-COP mean -0.066 against the 0.05 line.
- KiDS G-OUT-all Z -2.81 / -2.78.
- LoCuSS, CCCP and CLASH are at -0.07 to -0.09 dex (Z -2.9 to -7.2).
- XXL goes to FAILS LOW.

Criteria: `FROZEN_CRITERIA.md`, frozen before any graded number. The sha256 values and the UTC time are in `FROZEN_SHA256.txt`; after the run, all four hashes re-check OK. Amendments: `AMENDMENTS.md` holds only A0, a disclosure made before any number.

The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. K2 is a candidate, NOT ADOPTED. No rule is adopted. Nothing here says the data favour the framework over LCDM. The scorecard, row 20 and `project_apeiron` are untouched. Nothing is committed and nothing was downloaded.

## How K2 obtains M_b,tot
K2 sets its cold dark energy, at r_ta, to X_nat x M_b,tot (X_nat = 5.2715). It takes M_b,tot unchanged from the record's chain (X73 `_gc2_ext`):

**M_b,tot = (1 + f\*) x M_gas,ext(< r_ta)**

- M_gas,ext is a beta model (r_c = 0.15 R500, beta 2/3), normalised to the **measured** M_gas500 at R500.
- Beyond R500 it continues with density slope -2.777 out to r_ta.
- r_ta = r_ta_com(M_b,tot) / (1 + z) is solved self-consistently.

So M_b,tot is **not** a cosmic baryon fraction of an independent patch mass, and **not** "retained gas + stars + expelled gas". It still scales with the measured gas, slightly faster than linearly.

On ESH1's 62 clusters (`k2s1_mbtot.out`):
| quantity | value |
|---|---|
| M_b,tot / M_gas500 | 4.31 (16-84 %: 4.04-4.44) |
| r_ta / R500 | 7.5 |
| d ln M_b,tot / d ln M_gas | 1.18 |
| M_b,tot at f\* 0.323 / at f\* 0.034 | 1.338 |

K2 therefore does not cut the tie to the measured gas. It only moves the charge inward, onto the collisionless profile.

The gas-rich samples are over-predicted anyway, for two reasons that act together:
- K2's inward move already sat 0.05 dex over X-COP at the record's stars.
- Measured stars then raise M_b,tot on every cluster, gas-rich ones included.

## Key table
Primary stars (SBC1 A22c + 7 % ICL; M19 for LoCuSS; C18 for SPT). Values are canonical, h 0.672 / 0.686. The alt footing is identical to 4 decimals on every key: the cluster path takes no a0. "rec" is K2 at the record's f\* 0.034 (CAG3); "SBC1" is the record law with measured stars.

| key | base word (record) | K2 at rec f\* 0.034 | SBC1 (measured stars) | **K2 + measured stars** | **word** |
|---|---|---|---|---|---|
| HSC H-Z L_out | STILL FAILS (+0.239) | +0.110 / +0.123 | +0.152 / +0.165 | **+0.042 / +0.055 +- 0.028 (Z 1.50 / 1.99)** | **PASSES** |
| HSC H-Z L_anc | STILL FAILS | +0.096 / +0.110 | +0.131 / +0.144 | +0.037 / +0.051 (Z 1.82 / 2.51) | NO VERDICT (cells disagree) |
| HSC shape A | PASSES | +0.012 | +0.018 | +0.003 / +0.002 | PASSES |
| HSC H-A all 63 L_out (cross-check) | | | | +0.036 / +0.049 (Z 1.22 / 1.65) | PASSES |
| LoCuSS L_S | PASSES | -0.060 | -0.022 | -0.091 / -0.077 +- 0.013 (Z -7.2 / -6.0) | NO VERDICT (STRAINS) |
| CCCP L_S | PASSES | -0.054 | -0.022 | -0.085 / -0.071 +- 0.016 (Z -5.5 / -4.6) | NO VERDICT (STRAINS) |
| CLASH L_S | PASSES | -0.063 | -0.041 | -0.087 / -0.072 +- 0.025 (Z -3.5 / -2.9) | NO VERDICT (STRAINS) |
| XXL L_S | NO VERDICT (cells disagree) | -0.056 | -0.025 PASSES | **-0.149 / -0.136 +- 0.046 (Z -3.2 / -2.9)** | **FAILS LOW** (not a BREAK by the frozen rule: XXL did not pass at base) |
| SPT x HST L_S | PASSES | -0.071 | -0.018 | -0.093 / -0.071 +- 0.063 | PASSES |
| eFEDS 2e14, z 0.35 | STILL FAILS | +0.240 | +0.282 | +0.132 / +0.145 +- 0.050 (Z 2.6 / 2.9) | STILL FAILS |
| eFEDS 5e13, z 0.35 | NO VERDICT (no power) | +0.400 | +0.405 | +0.214 / +0.227 +- 0.088 | STILL FAILS |
| KiDS G-OUT-M3 (row 20), median f\* 0.323 | fails (+4.41 / +4.07) | +1.51 / +1.33 | +1.49 / +1.30 | **-1.46 / -1.49** | PASSES |
| KiDS row 20 at the M3 tercile's own f\* 0.222 | | | +2.51 / +2.27 | **-0.43 / -0.51** | PASSES |
| **KiDS G-OUT-all** | PASSES (+0.82) | -1.20 / -1.18 | -0.72 / -0.71 | **-2.81 / -2.78** | **BREAKS** |
| KiDS G-MID-T3 | fails (+2.17 / +2.54) | +0.08 / +0.54 | +0.41 / +0.85 | -1.61 / -1.07 | PASSES |
| KiDS G-OUT-Mall | fails | +0.63 / +0.85 | +1.19 | -1.65 / -1.49 | PASSES |
| KiDS G-IN-all / G-IN-Mall | PASSES | -1.01 / -1.27 | -0.87 / -1.10 | -1.35 / -1.83 (h 0.686: -1.40 / -1.59) | PASSES (G-IN-Mall near the line) |
| KiDS G-MID-T1 / T2 / b | PASSES | | | -1.87 / -1.28 / +0.67 | PASSES (T1 near the line) |
| KiDS G-OUT-T1 / T2 / T3 / b / M1 / M2 | PASSES | | | -1.36 / -1.73 / -1.69 / +0.34 / -0.38 / -1.57 | PASSES |
| **X-COP (at measured f\* 0.121)** | PASSES (+0.013) | -0.047 (0.0615: -0.053) | -0.011 | **mean -0.066, rms 0.097** | **BREAKS** |
| groups | PASSES | +1.62 | +1.62 | +1.62 at every f\* | PASSES |
| SPARC | | identical | identical | grader output byte-identical (sorted JSON) to the record's BASE_0.034, in all 11 K2 / K2MUT jobs | PASSES |
| rows 35 / 37 (dwarfs) | | | | untouched (see below) | untouched |

KiDS cells: 4 per key (2 h x 2 footings); all KiDS cells per key are in `k2s1.out`. G-OUT-all fails in all 4 cells.

Rows 35 / 37 are untouched:
- The K2 hook acts only inside `zn1_fn` ("fs" mode, cluster path).
- The dwarf-row graders do not call `zn1_fn`. A grep of RB2's `rb2.py`, RB36's `rb36.py` and EFR1's `efr1.py` for `zn1_fn` / `zn1_def` finds nothing.

## Brackets (canonical, both h; every key re-graded)
| bracket | HSC L_out | X-COP mean | KiDS G-OUT-all | row 20 median / tercile | word |
|---|---|---|---|---|---|
| primary | +0.042 / +0.055 | -0.066 | -2.81 | -1.46 / -0.43 | BREAKS G-OUT-all, X-COP |
| ICL 0 | +0.047 / +0.060 (h 0.686 over 2) | -0.065 | -2.69 | -1.23 / -0.28 | same BREAKS set |
| ICL 0.40 | +0.020 / +0.033 | -0.075 | -3.36 | -2.46 / -1.12 (median fails low) | adds G-MID-T1, G-OUT-T2, G-OUT-T3, G-OUT-M2, G-IN-Mall |
| IMF x 1.5 | +0.007 / +0.020 | -0.078 | -3.69 | -3.07 / -1.56 | same added set as ICL 0.40 |
| IMF x 1.78 | -0.012 / +0.002 | -0.085 | -4.18 | -3.96 / -2.18 (both readings fail low) | adds also G-MID-T2 and LoCuSS (FAILS LOW, -0.121) |
| K18 (reported only) | +0.053 / +0.066 | -0.059 | -2.78 | -1.41 / -0.09 | BREAKS G-OUT-all, X-COP |

Every bracket keeps BREAKS. No bracket removes the X-COP or G-OUT-all break.

## Checks
| check | result |
|---|---|
| KA1 (CAG3's K2 at record stars) | HSC L_out at f\* 0.034 / 0.0615, both h: max diff 0. Record-grader K2 jobs 0.034 / 0.0615 vs CAG3's cache: max dZ 0, X-COP diff 0. PASS |
| KA2 (SBC1's base at measured stars) | H, LoCuSS, CCCP, CLASH, XXL, SPT, eFEDS 2e14: all diffs 0. PASS |
| KA3 (ESH1 base +0.2392) | diff 0. PASS |
| KA4 (hook "off" vs unhooked) | diff 0. PASS |
| K2 r_ta past the zoom edge | 0 of 1302 hook calls on HSC |
| MUTATE (K2's change sign-flipped, at measured stars) | HSC L_out: K2 moves -0.110 / -0.109 against SBC1; the mutant moves +0.148 / +0.146, in all 4 cells. **BITES** |
| MUTATE, reported | LoCuSS: K2 -0.070, mutant +0.083. KiDS row 20 (median): K2 -1.46, mutant +4.44 |
| Hand estimate | HSC PASSES: right (I said +0.01 to +0.03; found +0.04 to +0.06). G-OUT-all BREAKS: right (I said about -3; found -2.8). X-COP BREAKS: right (-0.07; found -0.066). LoCuSS / CCCP / CLASH STRAINS: right. Row 20: wrong. I expected an overshoot of about -2.3 at the median; it is -1.46, which passes. XXL FAILS LOW: I said NO VERDICT. |

## Reading
- K2 plus measured stars is the first combination in the record that brings the eRASS1 x HSC level, row 20 and the whole KiDS M-split set inside the line together.
- It does this by lifting every cluster, not just the gas-poor ones. M_b,tot still follows the measured gas, so the gas-rich, well-measured clusters gain too, and they were already on the line:
  - X-COP: -0.066.
  - LoCuSS / CCCP / CLASH: -0.07 to -0.09 dex.
  - XXL: -0.15.
- KiDS G-OUT-all overshoots for the same reason.
- The split GPC1 found has not gone away. What separates the clusters that pass from those that fail is their gas fraction, and an extra lift that ignores gas fraction cannot fit both groups.
- The cold dark energy normalisation still rides on the measured gas (exponent 1.18). So the remaining gap is the gas-fraction difference itself, about 0.16 dex between X-COP and eRASS1 at matched mass (CAG3).

## Limits
1. The record grader takes one f\* per job (SBC1 limit 1). Row 20 is read at two f\* values, and G-OUT-all at the stack median only. A per-cluster f\* inside the grader was not built.
2. Stars follow the gas radially, as in the record (SBC1 limit 2). That likely overstates stars in the outer bands. It would soften the G-OUT-all overshoot somewhat, but by an amount not measured here.
3. X-COP is graded on hydrostatic masses (CAG3 limit 3). A 10-20 % hydrostatic bias would move X-COP toward K2. XCV1's non-hydrostatic masses do not support that.
4. ESH1's limits carry over: diagonal errors, model n(z), no miscentring. The CAG2 / CAG5 sample limits also carry over: CCCP / CLASH / XXL stars come from the A22 relation, and LoCuSS stars from L_K x 0.75.
5. The STRAINS words are SBC1's qualifier: over 2 sigma, but offset under 0.12 dex. They are not counted as BREAKS by the frozen rule, though LoCuSS sits at Z -7.

## Run (from this folder; nothing downloaded; one process at a time; peak memory not measured, folder 3.4 MB)
```
python3 -I k2s1_mbtot.py      # 2 s        -> k2s1_mbtot.out / .json   (M_b,tot definition check, model-internal)
python3 -I k2s1_record.py K2_0.034 K2_0.0615 K2_0.10 K2_0.15 K2_0.20 K2_0.30 K2_0.45 K2_0.60 K2_0.80 K2MUT_0.30 K2MUT_0.45   # 6 min 24 s, 34-36 s per job -> cache_jobs/, record_run.log
python3 -I k2s1_grade.py      # 89 s       -> k2s1_results.json, k2s1.out (grade_run.log = console copy)
```
Read only:
- CAG3's `cag3_rules.py`, `cag3_kids.py`, `cag3_hsc.json` and its cache.
- SBC1's `sbc1_stars.py`, `sbc1_stars.json`, `sbc1_results.json` and its cache.
- The graders `esh1_grade.py`, `cag2_grade.py` and `cag5_grade.py`, each exec'd up to its read-out.
- The record's ZN1 / ZN4 grader and the CE1 c_f table.
