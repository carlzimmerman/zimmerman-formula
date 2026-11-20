# GLC2: the charge of expelled gas. The record's own rules FORCE "charge = X x baryons that fell in" (no new constant), but no observable on disk fixes "fell in" predictively. The one predictive route (stars mark infall, G2) closes the eRASS1 x HSC level and both eFEDS groups points, then BREAKS ten KiDS keys and strains LoCuSS / CCCP / CLASH [FRAGILE]. G1 (total mass) and G3 (energy) are NOT PREDICTIVE; G4 (chemistry) NO VERDICT, no data

Criteria: `CANDIDATES_FROZEN.md`, frozen before any grading script or graded number (sha256 and UTC time in `FROZEN_SHA256.txt`;
re-checked OK after the run). `AMENDMENTS.md`: none. The lane is not blind (CAG2, CAG3, CAG5, ESH1, GPC1, SBC1, K2B1 and K2S1 were known).
kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Every
candidate is NOT ADOPTED. Nothing here says the data favour the framework over LCDM. Nothing edits the scorecard, row 20 or
`project_apeiron`. Nothing was committed and nothing was downloaded.

## Verdict
| id | B_in ("baryons that fell in") from | word |
|---|---|---|
| G1 FELLIN-MASS | total mass, B_in = M_tot / (1 + X) | **NOT PREDICTIVE**: the lensing prediction is the input mass |
| **G2 STAR-CLOSURE** | stars, which are never expelled; lambda = B_in / B_ret = max(1, s / s_c), where s = M* / M_b and s_c is X-COP's value (X-COP is the record's closed-box class) | **BREAKS KiDS G-IN-all, G-IN-Mall, G-MID-T1, G-MID-T2, G-MID-b, G-OUT-all, G-OUT-T1, G-OUT-T2, G-OUT-T3, G-OUT-M2 [STRAINS LoCuSS, CCCP, CLASH] [FRAGILE: IMF x 1.78 also BREAKS CLASH]**, on both footings |
| G3 ENERGY | feedback energy / binding energy | **NOT PREDICTIVE** (it needs an efficiency, which is a new constant) |
| G4 CHEMISTRY | ICM metal deficit against the stellar yield | **NO VERDICT** (no per-cluster ICM abundances on disk) |

What G2 does:
- It is the first rule in the record that moves the right way on every gas-poor sample at once:
  - eRASS1 x HSC: L_out goes from +0.152 to **-0.032 +- 0.028, PASSES**.
  - eFEDS 2e14 goes from +0.28 (STILL FAILS) to **-0.07, PASSES**.
  - eFEDS 5e13 goes from +0.40 to **-0.07, PASSES**.
  - SPT, X-COP and groups are unchanged.
- It overshoots everywhere M*/M_gas is large:
  - KiDS: lambda is 2.26 at the stack median, and G-OUT-all reads Z -6.8.
  - Row 20 overshoots: Z -11.0 at the median, -3.6 at the tercile.
  - XXL: -0.32, FAILS LOW.
- The massive per-cluster samples are pushed 0.05-0.06 dex below their data. Their lambda is 1.05-1.15, not 1.

The data ask for this charge per baryon (D1, a reported diagnostic):

| sample | lambda the data ask for | lambda that stars give |
|---|---|---|
| eRASS1 x HSC | about 1.5 | 1.74 (16-84 %: 1.27-2.42) |
| LoCuSS / CCCP | 1.0; every +0.25 in lambda costs them about 0.08 dex | 1.05 / 1.12 |
| KiDS stack | - | 2.26 |

Stars point in the right direction, but they rise too steeply toward low mass. The reason is that M*/M_b climbs toward groups even where the gas is not missing.

## Derivation (from the record's own principles)
1. **Rule 5 states the answer.** THEORY_ASSEMBLED section 1, line 5: "for a hot system 5.41 times the baryons that fell in (RB1) ... A body that brought no charge has no halo."
   - The charge is a conserved current (line 2), so expelling gas after infall cannot remove charge.
   - "Debris that brought no charge: Newton" is the same rule read the other way: charge follows what was brought, not what is there now.
2. **The galaxy branch already counts this way.** PD1's share is the cold dust of the whole Lagrangian sphere of the turnaround shell, which is X times that sphere's baryons.
   - That is about 59.5 / 5.41 = 11 times the retained central baryons.
   - Xsh (59.49 / 59.50 at z 0, 55.72 at z >= 1) is "charge per baryon brought", written per retained baryon.
   - The forest / halo-list lanes (FRZ1, FZS1, JNT2) take the halo mass as input, so there B_in = FB M_ta is given. They conserve the patch to 6.7e-16.
3. **The cluster path substitutes "retained" for "fell in".** It sets the cold dark energy to X_nat M_b(< R2), and X_nat M_b,tot at r_ta, with M_b built from the measured, retained gas.
   - M_b,tot is 4.31 M_gas500 and scales as M_gas^1.18 (K2S1).
   - This substitution is exact only for a closed box. RB1 gate 1 gives f_ret 0.96-1.10 for X-COP and 0.60 for groups.
4. **Forced rule (no new constant).** M(< r) = M_b,ret(< r) + lambda x C_record(< r), with lambda = B_in / B_ret >= 1.
   - The charge is collisionless (Bullet), so it keeps the layout of the patch at infall.
   - The baryon term is what is there now.
   - The collisionless response to losing a few per cent of the total mass is second order and is dropped.
   - The galaxy branch is unchanged, because it already counts B_in.
   - K2, by contrast, kept M_b,tot tied to the measured gas, which is why it lifted every cluster alike.
5. **What fixes B_in for a real cluster? Nothing on disk, predictively.**
   - Stars plus retained gas are measured. The expelled gas is not: no census from R500 to r_ta exists. That census is the record's own open test.
   - Total mass gives B_in, but makes the rule NOT PREDICTIVE (G1).
   - Energy and entropy routes need a feedback efficiency or an LCDM-calibrated entropy baseline (G3).
   - Chemistry needs ICM metallicities (G4).
   - Stars give a predictive closure only by assuming that every system has the stellar share of fell-in baryons that X-COP has (G2). That assumption is what fails.

**Same rules for LCDM.** LCDM faces the identical question: its baryon-fraction test from measured gas falls short on the same gas-poor clusters (CAG1, CAG5). Its passes use halo masses calibrated on the same shear, which is G1's non-predictive route.

## Candidates table (G2, primary stars = SBC1 primary; canonical; h 0.672 / 0.686; alt identical to 4 decimals everywhere)
| key | base at measured stars (SBC1) | **G2** | word |
|---|---|---|---|
| HSC H-Z L_out | +0.152 / +0.165 | **-0.032 / -0.020 +- 0.028** | PASSES |
| HSC L_anc | +0.131 | -0.074 / -0.061 (Z -3.7 / -3.0) | NO VERDICT (over 2, offset < 0.12 dex) |
| HSC shape A | +0.018 | +0.042 | PASSES |
| H-A all 63 L_out (cross-check) | | -0.039 / -0.026 | PASSES |
| LoCuSS L_S (lambda 1.05) | -0.022 | -0.071 / -0.057 +- 0.015 (Z -4.6) | NO VERDICT (STRAINS) |
| CCCP (lambda 1.12) | -0.022 | -0.070 / -0.056 (Z -6.2) | NO VERDICT (STRAINS) |
| CLASH (lambda 1.15) | -0.041 | -0.103 / -0.088 (Z -7.1) | NO VERDICT (STRAINS) |
| XXL (lambda 2.55) | -0.025 | -0.319 / -0.307 (Z -6.1) | FAILS LOW (base word NO VERDICT, so not a BREAK) |
| SPT x HST (lambda 1.00) | -0.018 | -0.019 / +0.001 | PASSES |
| eFEDS 2e14, z 0.35 (lambda 2.51) | +0.282 STILL FAILS | **-0.073 / -0.061 +- 0.070** | PASSES |
| eFEDS 5e13 (lambda 3.46) | +0.405 | **-0.070 / -0.058 +- 0.119** | PASSES |
| KiDS G-OUT-M3 (row 20), median f* 0.323 (lambda 2.26) | +1.49 / +1.30 | -11.02 / -10.57 | FAILS LOW (overshoot) |
| row 20 at the tercile's own f* 0.222 (lambda 1.68) | +2.51 / +2.27 | -3.63 / -3.55 | FAILS LOW (overshoot) |
| KiDS G-OUT-all | -0.72 | -6.82 / -6.74 | **BREAKS** |
| KiDS G-IN-all / G-IN-Mall | -0.87 / -1.10 | -3.70 / -5.82 | **BREAKS** |
| KiDS G-MID-T1 / T2 / b | pass | -4.16 / -4.91 / -2.36 | **BREAKS** |
| KiDS G-OUT-T1 / T2 / T3 / M2 | pass | -2.31 / -3.78 / -5.53 / -4.86 | **BREAKS** |
| KiDS G-MID-T3 / G-OUT-Mall | fail at base | -8.78 / -7.50 | FAILS LOW (overshoot) |
| KiDS G-OUT-b / G-OUT-M1 | pass | -1.47 / -0.78 | PASSES |
| X-COP at f* 0.121 (lambda 1 by construction, not independent) | -0.011 | -0.011, rms 0.074 | PASSES |
| groups | +1.62 | +1.62 | PASSES (this key does not see the cluster-path cold function; CAG3 limit 6) |
| SPARC | | grader output byte-identical to SBC1's BASE_0.034 in all 20 jobs | PASSES |
| rows 35 / 37, galaxy branch | | untouched: the hook sits only inside zn1_fn "fs" mode, and grep finds no zn1_fn / zn1_def in rb2.py, rb36.py or efr1.py | untouched |

At the record's stars (one f* 0.034 everywhere), lambda = 1 for every cluster, so G2 equals the record exactly (KA4). The record's universal f* carries no information about gas loss.

**Brackets** (canonical, both h; s_c is recomputed under each rule):
- Every bracket keeps the same ten KiDS breaks and the STRAINS.
- IMF x 1.78 adds a CLASH BREAK. That is the FRAGILE flag.
- Under IMF x 1.5, IMF x 1.78 and K18, the HSC L_out word moves to NO VERDICT (over 2, overshoot).
- K18 (reported only) also breaks SPT and KiDS G-OUT-b, and puts eFEDS at FAILS LOW.
- The gas +-0.04 dex bracket keeps HSC L_out at PASSES (-0.043 / -0.021).

## Checks
| check | result |
|---|---|
| KA1: hook off and base at f* 0.034 vs ESH1 +0.2392 | diff 0, PASS |
| KA2: base at measured stars vs SBC1 (HSC, LoCuSS, CCCP, CLASH, XXL, SPT, eFEDS 2e14) | all diffs 0, PASS |
| KA3: record grader, hook off at f* 0.30 vs SBC1's BASE_0.30; record base G-OUT-M3 at 0.034 is +4.41 / +4.07, X-COP +0.013 | max dZ 0, X-COP diff 0, PASS |
| KA4: G2 at the record's stars equals base | diff 0, PASS |
| footings | canonical = alt to 4 decimals on every key (the cluster path takes no a0) |
| MUTATE (the change sign-flipped), HSC L_out | G2 moves -0.184, the mutant +0.276, in all 4 cells: **BITES**. Reported: LoCuSS -0.049 vs +0.055; KiDS G-OUT-M3 -11.0 vs +11.3 |
| hash re-check after the run | 3 of 3 OK |
| hand estimate | right on: HSC L_out (I said -0.05; found -0.03), L_anc overshoot NO VERDICT, STRAINS on LoCuSS / CCCP / CLASH, XXL FAILS LOW, KiDS BREAKS, X-COP unchanged. eFEDS 2e14 and 5e13 PASSES were also right. Not foreseen: the IMF x 1.78 bracket breaking CLASH (the FRAGILE flag) |

## Limits
1. In-sample stellar masses come from the A22 M*-M500 relation for HSC, CCCP, CLASH, XXL, eFEDS and KiDS. So G2's B_in = M* / eps_c partly carries the lensing-calibrated M500 (as M500^0.85). Only LoCuSS, SPT and four X-COP clusters have direct stars.
2. eps_c is X-COP's own stellar share, so the X-COP key is not independent of G2.
3. The record grader takes one f* per job, so the KiDS keys are read at the stack median and the tercile f* (SBC1 / K2S1 limit 1). Using per-cluster lambda inside a stack would change the numbers but not the sign: lambda >= 1.68 at both readings.
4. B_in is assumed to share the retained gas's radial shape. That gives a uniform lambda on the record's layout.
5. Stars follow the gas radially, as in the record (SBC1 limit 2).
6. ESH1, CAG2 and CAG5 limits carry over: diagonal errors, model n(z), relation stars with no intrinsic scatter.
7. G3 and G4 were not computed. Their words come from what they would need, not from a run.
8. The deciding observations:
   - a baryon census (gas plus stars) from R500 to r_ta around groups and gas-poor clusters, with a lensing mass;
   - ICM metal budgets (iron mass against the stellar yield) per cluster, comparing gas-poor and gas-rich systems at matched stellar mass.

## Run (from this folder; nothing downloaded; one process at a time; folder 1.8 MB)
```
python3 -I glc2_record.py    # 20 record-grader jobs, 34-37 s each (about 12 min) -> cache_jobs/, glc2_jobs.json, record_run.log
python3 -I glc2_grade.py     # 88 s -> glc2_results.json, glc2.out (grade_run.log = console copy)
```
These are read only:
- `glc2_rules.py`, this lane's frozen rules.
- SBC1's `sbc1_stars.py`, `sbc1_stars.json`, `sbc1_results.json` and its cache.
- CAG3's `cag3_kids.py` driver.
- ESH1's `esh1_grade.py`, CAG2's `cag2_grade.py` and CAG5's `cag5_grade.py`, each exec'd up to its read-out, wired as in K2S1.
- The record's ZN1 / ZN4 grader and the CE1 c_f table.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
