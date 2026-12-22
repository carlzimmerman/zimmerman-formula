# SYN5 RESULT: NONE DOES (canonical) / NONE DOES (alt)

**No single property of a system says how far the bare law misses.** Forty-two kinds of system were put in one table with today's numbers. Law speed, g_bar, hot gas, baryon mass and dynamical time were each tried as a line and
as a step. All ten fail by a wide margin on both footings (best p 9e-16 / 2e-15, against a line of 0.05). The misses run from -0.84 dex (DF2 and DF4) to +1.12 dex (Coma's diffuse dwarfs), in both directions.

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Criteria 99b687b7d8, `CANDIDATES.md` 5ea559d71a (alone, before any fit).
Not blind: the stored values were known. Unreviewed: the lane rule asks for a repeat by someone who has not read this code.

## The ten frozen descriptions, all 42 rows, shared errors in

A constant gives chi2 321 / 322 on 41.

| variable | line, chi2 on 40 | step, chi2 on 39 |
|---|---|---|
| **law speed** | 210 / 208 | **155 / 153** (step at 79 / 83 km/s: -0.48 below, +0.26 above on canonical) |
| hot-gas fraction | 177 / 181 | 193 / 198 |
| baryon mass inside the radius | 228 / 227 | 192 / 193 |
| dynamical time over age | 276 / 280 | 232 / 238 |
| g_bar | 321 / 322 | 293 / 297 |

- **g_bar orders nothing.** Its line gains nothing over a constant. That is a statement about the law's own variable: whatever is missing is not a different curve of g_bar.
- **Dynamical time, which CAG6 never tried, is no better.** Diffuse discs and the cores of X-COP clusters sit at the same value (0.0096 and 0.0098) with misses of -0.42 and +0.46.
- **The sign flips and no variable follows it.** Diffuse discs lie 0.4 to 0.7 dex below the law, ordinary discs of nearly the same speed (66 against 95 km/s) lie on it. Groups and clusters lie 0.1 to 0.5 above.
- The five variables are about four: speed and mass differ only by how much of the system the radius encloses. With ten looks, noise alone would lift a false one over the line at most 40 per cent of the time, so the failure is not a matter of luck.

## What changes the word: nothing that was fixed in advance

| choice | best of ten, p, canonical / alt |
|---|---|
| shared errors in (frozen) | 9e-16 / 2e-15 |
| same sizes, independent | 3e-17 / 9e-17 |
| CAG6's errors only | 6e-25 / 6e-24 |
| early-type stars +0.15 dex | 6e-16 / 1e-15 |
| diffuse discs at their central chain | 1e-15 / 2e-15 |
| without hosted dwarfs and globulars (34 rows; hot gas) | 2e-6 / 1e-6 |
| also without diffuse discs (32 rows; mass step) | 9e-4 / 1e-3 |
| CAG6's kinds of row, today's values (22; mass step) | 1e-3 / 1e-3 |
| any one class left out | at most 2e-6 |

The scatter that would let one description pass is 0.20 dex for all rows, 0.12 without the hosted systems, 0.09 without the diffuse discs as well. The frozen floor is 0.07.

## After the fact: how much of the failure comes from old rows with guessed errors

Fourteen rows (marked *) still carry CAG6's ledger values, whose 0.05 dex error is assumed, not measured. Among them are most of the largest misses: galaxy pairs, CLASH, the Bullet, X-COP's inner rows, eRASS1 groups, tidal dwarfs.
This split was thought of after the result was seen, and it sets no word.

| rows with a measured error | constant | best | what passes at p 0.05 |
|---|---|---|---|
| all 28 | 130 / 130 on 27 | speed step, p 4e-6 / 6e-6 | nothing |
| without hosted, 21 | 61 / 60 on 20 | speed step, p 0.15 / 0.18 | speed step; hot gas line 0.14 / 0.10 |
| without hosted, X-COP's inner rows back, 23 | 77 / 77 on 22 | p 0.024 / 0.024 | nothing |
| without hosted and diffuse, X-COP's inner rows back, 21 | 35 / 35 on 20 | hot gas line p 0.54, mass step 0.56 | hot gas, speed, mass, and the time step; **not g_bar, not the time line** |

- So for discs, isolated lenses, X-ray ellipticals, groups and clusters with measured errors, hot gas, speed and mass each describe the misses well enough, and the data cannot say which. FLP1 reached the same tie between speed and hot gas on other grounds.
- That is a weak statement. The subset was chosen after the fact, it leaves out the rows that hurt, and with X-COP's inner rows out as well even a constant passes (chi2 21 / 20 on 18).
- The hosted systems break every description by themselves: tidal dwarfs and Coma's diffuse dwarfs sit at the same dynamical time (0.006) with misses of -0.68 and +1.12.

**Two variables, POST HOC** (the two allowed). Hot gas and time: chi2 164 / 166 on 39 for all rows, 71 / 70 on 31 without hosted (p 6e-5 / 8e-5). Hot gas and g_bar: 165 / 165 and 76 / 75. Neither is acceptable.

## Form B, rule 6 as worded, rule 5 as written

NONE DOES here too. On the 28 rows that can be read both ways the best description is a speed step, p 3e-9 / 6e-9; without hosted systems, 20 rows, p 0.004 / 0.006.
Inside R_3 form B is the law, so discs, dwarfs and the groups at R2500 miss by the same amounts. The clusters move onto the rule's floor (-0.06 to +0.21), where a value above the floor is allowed and counts for nothing.
The 200 kpc and 0.7 Mpc lenses stay 0.16 to 0.19 dex short; that is form B's known lensing miss, not a new one.

## The table

D = log10(g_obs / g_law), dex, baryons only. * = error assumed. Speed, g_bar, mass and time on canonical. "At most": form B adds only outside R_3, so the miss can only be smaller. Lens rows: D is the log of the lensing amplitude.
Files under `closure_*` unless named; `u10_ledger.py` is in `hunt_2026/`.

| row | D canonical | D alt | own error | radius, kpc | law speed, km/s | lg g_bar | hot gas | lg M_b | t_dyn / age | form B, canonical / alt | source |
|---|---|---|---|---|---|---|---|---|---|---|---|
| sparc_in | -0.018 | -0.039 | 0.019 | 2.13 | 95 | -10.60 | 0.00 | 8.91 | 0.0024 | same | real_research/data/sparc_data, COMPUTED |
| sparc_out | -0.003 | -0.040 | 0.010 | 11.7 | 95 | -11.15 | 0.00 | 9.85 | 0.0080 | same | real_research/data/sparc_data, COMPUTED |
| diskmass* | +0.172 | +0.143 | 0.050 | 8.63 | 145 | -10.48 | 0.00 | 10.25 | 0.0043 | same | u10_ledger.py:72 |
| mw_kz* | -0.127 | -0.148 | 0.050 | 8.2 | 175 | -9.89 | 0.00 | 10.80 | 0.0026 | same | u10_ledger.py:71 |
| mw_out | +0.037 | +0.030 | 0.019 | 14.5 | 184 | -10.25 | 0.02 | 10.93 | 0.0047 | same | GAX1_giant_distances/RESULT.md:32; SUN1_solar_motion_test/RESULT.md:46 |
| rc100 | -0.120 | -0.136 | 0.106 | 5.55 | 182 | -9.56 | 0.00 | 10.78 | 0.0053 | same | closure_2026_12_07/RCR1_rc100_raw_refit/RESULT.md:30,33 |
| hud | -0.422 | -0.459 | 0.055 | 8.52 | 66 | -11.64 | 0.00 | 9.07 | 0.0096 | same | closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md:58 |
| agc114905 | -0.727 | -0.765 | 0.119 | 9.9 | 63 | -11.82 | 0.00 | 9.02 | 0.0115 | same | closure_2026_12_08/HCR1_hud_joint_corner/hcr1.py:215-223 |
| kids_late | -0.024 | -0.064 | 0.085 | 200 | 170 | -12.63 | 0.15 | 10.83 | 0.1054 | -0.08 / -0.10 | LTP1_late_type_lensing_prediction/evidence (CAG6 KA1) |
| kids_early | +0.214 | +0.175 | 0.015 | 200 | 178 | -12.55 | 0.30 | 10.91 | 0.1009 | +0.16 / +0.14 | LTP1_late_type_lensing_prediction/evidence (CAG6 KA1) |
| atlas3d* | +0.079 | +0.062 | 0.050 | 2.72 | 130 | -9.66 | 0.01 | 10.06 | 0.0012 | same | u10_ledger.py:68 |
| pne* | +0.054 | +0.033 | 0.050 | 7.9 | 183 | -9.87 | 0.03 | 10.78 | 0.0025 | same | u10_ledger.py:66 |
| sluggs_low* | +0.045 | +0.025 | 0.050 | 7.3 | 182 | -9.81 | 0.02 | 10.77 | 0.0023 | same | u10_ledger.py:67 |
| sluggs_massive* | +0.323 | +0.297 | 0.050 | 20.9 | 238 | -10.17 | 0.15 | 11.33 | 0.0053 | same | u10_ledger.py:64 |
| slacs* | +0.065 | +0.058 | 0.050 | 4.07 | 229 | -9.03 | 0.01 | 11.05 | 0.0010 | same | u10_ledger.py:73 |
| xray_ell | +0.210 | +0.189 | 0.076 | 20 | 233 | -10.13 | 0.15 | 11.33 | 0.0050 | same | closure_2026_11_06/QX18_elliptical_gate/README.md:14 |
| li_200 | +0.240 | +0.201 | 0.026 | 199 | 177 | -12.55 | 0.25 | 10.90 | 0.0951 | +0.18 / +0.17 | li2026 clean1, NWT12R_blind_review/blind_ratio.py case D, COMPUTED |
| li_1M | +0.123 | +0.082 | 0.039 | 706 | 177 | -13.65 | 0.25 | 10.90 | 0.3408 | +0.16 / +0.16 | li2026 clean1, NWT12R_blind_review/blind_ratio.py case D, COMPUTED |
| pairs* | +0.553 | +0.514 | 0.050 | 141 | 211 | -11.95 | 0.20 | 11.20 | 0.0471 | at most +0.55 / +0.51 | u10_ledger.py:75 |
| kt_groups | +0.196 | +0.154 | 0.100 | 300 | 236 | -12.41 | 0.60 | 11.40 | 0.0895 | at most +0.20 / +0.15 | CAG6_cross_scale_lensing_deficit/FROZEN_CRITERIA.md:43 |
| erass1_groups* | +0.420 | +0.380 | 0.050 | 409 | 277 | -12.41 | 0.75 | 11.67 | 0.1143 | at most +0.42 / +0.38 | u10_ledger.py:47 |
| lov2500 | +0.322 | +0.294 | 0.056 | 224 | 466 | -11.42 | 0.75 | 12.14 | 0.0426 | same | FLP1_flip_shape_galaxies_clusters/RESULT.md:37 |
| lov500 | +0.161 | +0.123 | 0.018 | 526 | 466 | -11.72 | 0.80 | 12.58 | 0.0788 | at most +0.16 / +0.12 | FLP1 flp1_a1.json out.E |
| efeds5 | +0.200 | +0.162 | 0.188 | 491 | 483 | -11.60 | 0.80 | 12.64 | 0.0975 | +0.21 / +0.21 on the floor | CLD_ten_cluster_doors/cld_combine.out:50-65; CLD01 cld01.out:85-97 |
| efeds20 | +0.194 | +0.157 | 0.071 | 736 | 714 | -11.27 | 0.84 | 13.32 | 0.0969 | +0.06 / +0.06 on the floor | CLD_ten_cluster_doors/cld_combine.out:50-65; CLD01 cld01.out:85-97 |
| xxl | +0.204 | +0.167 | 0.057 | 698 | 655 | -11.37 | 0.84 | 13.17 | 0.0965 | +0.12 / +0.12 on the floor | CLD_ten_cluster_doors/cld_combine.out:50-65; CLD01 cld01.out:85-97 |
| hsc | +0.249 | +0.212 | 0.036 | 951 | 839 | -11.21 | 0.86 | 13.60 | 0.1015 | +0.09 / +0.09 on the floor | CLD_ten_cluster_doors/cld_combine.out:50-65; CLD01 cld01.out:85-97 |
| kidscl | +0.138 | +0.102 | 0.055 | 710 | 694 | -11.29 | 0.85 | 13.27 | 0.0878 | +0.01 / +0.01 on the floor | CLD_ten_cluster_doors/cld_combine.out:50-65; CLD01 cld01.out:85-97 |
| pointed | +0.223 | +0.188 | 0.030 | 1.33e+03 | 1118 | -11.00 | 0.88 | 14.10 | 0.0949 | -0.03 / -0.03 on the floor | CLD_ten_cluster_doors/cld_combine.out:50-65; CLD01 cld01.out:85-97 |
| xcop_core* | +0.458 | +0.430 | 0.050 | 50 | 1057 | -10.31 | 0.60 | 11.94 | 0.0098 | not graded | u10_ledger.py:38 |
| xcop_02* | +0.437 | +0.406 | 0.050 | 246 | 1057 | -10.62 | 0.80 | 13.02 | 0.0272 | not graded | u10_ledger.py:44 |
| xcop_500 | +0.209 | +0.174 | 0.030 | 1.23e+03 | 1057 | -11.03 | 0.87 | 14.00 | 0.0812 | -0.06 / -0.06 on the floor | LCR1_looks_like_a_cluster/RESULT.md:28 |
| clash* | +0.533 | +0.503 | 0.050 | 200 | 881 | -10.47 | 0.70 | 12.99 | 0.0292 | not graded | u10_ledger.py:39 |
| bullet* | +0.496 | +0.467 | 0.050 | 300 | 1056 | -10.41 | 0.70 | 13.40 | 0.0327 | not graded | u10_ledger.py:40 |
| lg_field | +0.004 | -0.033 | 0.517 | 0.32 | 15 | -11.56 | 0.00 | 6.31 | 0.0017 | same | closure_2026_11_06/SE2_step_as_systematics/se2.json (LG field) |
| mw_classical | +0.285 | +0.248 | 0.239 | 0.406 | 12 | -12.18 | 0.00 | 5.90 | 0.0028 | same | closure_2026_11_06/SE2_step_as_systematics/se2.json (MW classical) |
| m31_bright | +0.255 | +0.218 | 0.228 | 0.299 | 9 | -12.48 | 0.00 | 5.32 | 0.0029 | same | closure_2026_11_06/SE2_step_as_systematics/se2.json (bright M31) |
| mw_ufd | +0.610 | +0.571 | 0.310 | 0.071 | 3 | -13.13 | 0.00 | 3.43 | 0.0021 | same | closure_2026_11_06/SE2_step_as_systematics/se2.json (MW ultra-faint) |
| coma_udg | +1.120 | +1.075 | 0.301 | 1.9 | 26 | -12.16 | 0.00 | 7.25 | 0.0062 | same | closure_2026_11_06/SE2_step_as_systematics/se2.json (Coma UDGs) |
| df2_df4 | -0.840 | -0.880 | 0.100 | 1.42 | 35 | -11.39 | 0.00 | 7.77 | 0.0033 | same | closure_2026_11_09/RB2_form_b_hosted_rows/RESULT.md:19 |
| tdg* | -0.683 | -0.720 | 0.050 | 4.8 | 58 | -11.45 | 0.00 | 8.77 | 0.0063 | same | u10_ledger.py:74 |
| gc_outer | -0.335 | -0.372 | 0.157 | 0.0197 | 4 | -11.43 | 0.00 | 4.01 | 0.0004 | same | SHO31_review_model_a/sho31.out:66,71,84-91; HSX5 hsx5_clusters.out |

Wide binaries, separate, not fitted: -0.026 +- 0.048 / -0.038 +- 0.043 against the middle of the law's band (README.md:133). They sit on the bare law, but Gaia DR4 cannot tell that from Newton.

**What moved since CAG6.** Its ledger used another curve, 1 / (1 - exp(-sqrt y)); on the law's own curve those rows fall by up to 0.02 dex. Groups at R2500 are graded alone (+0.32 / +0.29) instead of averaged with R500 (+0.16 / +0.12).
eRASS1's clusters are read from HSC and KiDS shear with the corrected gas (+0.25 and +0.14 / +0.21 and +0.10), not from catalogue masses (+0.33 / +0.30). Cold gas is counted for the isolated lenses. CAG6's own word, no single pattern, stands.

## What could be wrong

1. **The largest weakness: 14 of 42 errors are assumed.** One in three rows has a 0.05 dex error nobody measured, and those rows drive the failure once hosted systems are set aside. New values with errors for the pairs, CLASH, the Bullet, DiskMass and eRASS1's groups would
   decide whether hot gas, speed or mass can carry the isolated systems. The full-set word does not hang on them: the 28 measured rows fail alone.
2. **Hot-gas fractions and the enclosed-to-total mass factors are hand inputs**, as in CAG6. They were fixed before the fits. The hot-gas floor of 0.003 sets where the cold rows sit on a logarithmic axis.
3. **Hosted systems.** Tidal dwarfs, DF2 / DF4, Coma's dwarfs and satellites are compared with the isolated law. An external field or tides could move them by several tenths; the globulars have the Milky Way's field in, the others do not.
4. **Several rows are derived, not measured here.** Six cluster rows turn a residual against form B into a total mass at R500 (6.41 x 10^r x baryons), so form B's profile shape and the gas corrections of the CLD lanes are inside them. The outer Milky Way row turns km/s into dex.
5. **Diffuse discs** use the friendliest justified corner; AGC 114905 uses its central inclination of 31 degrees. Its upper end is the 3.55 times the baryons' pull that NWT15 quotes, against the law's 8.55 / 9.34.
6. The shared-error sizes are my choices from the sources' own scatter. Taking them out makes the best fit worse, not better.
7. li_200 and li_1M were computed here without neighbours or a host term, while lane SYN1 was still running. If SYN1 differs, its numbers replace mine; leaving out all four lens rows does not change the word.
8. SPARC helped fix kappa, so its two rows near zero are not an independent success.

## Checks

K1: CAG6's rows return 57.14 / 15, 47.66 / 17 and 53.35 / 17. K2 to K5 pass (K4 after a coding slip, `DEPARTURES.md` 1). A second solver agrees to 1e-13. MUTATE (a planted line in dynamical time) turns the word into ONE VARIABLE ORDERS THEM on both footings and exits 1.
numpy prints harmless matrix warnings on this machine; the second solver is the check on that. No Lean certificate: the lane makes no exact statement.

Expected: NONE DOES (0.93), right. Hot gas least bad on all rows (0.5): wrong, a speed step is; right without hosted systems. Independent errors, same word: right.

Run: `syn5_rows.py`, `syn5_fit.py`, `syn5_fit.py --mutate`, `syn5_posthoc.py` (python3 -B, seconds each). Termination line: SYN5; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
