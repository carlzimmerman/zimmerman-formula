# LCT1 RESULT: of ten tests said to split the law from LCDM, the record has worked nine; the one open and runnable on disk (RAR residuals) finds only a measurement correlation on the predictions

> **Information only, POST HOC.** Changes no row word and no gate word, relabels nothing, adopts nothing. kappa = 1/2
> and the share 5.41 FITTED. Footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2). Rule 6 and P9 stay
> ADOPTED. Cold dark energy is a gravitating field component, never a particle. Nothing here says the data favour
> either side.

**Files.** Criteria `FROZEN_CRITERIA.md` (77f1a671db, committed alone first); departures D1 (rows 9-10, e2ce420097) and
D2 (Part B's properties and predictions, a59c306d5e), each committed alone before use; `MAP.md` with `check_lct1.py`
(61 excerpts verbatim at 4b78b6fcd1: ALL CHECKS PASS; the planted-error twin FAILS); Part B `lct1_rar_residuals.py` with
known answers `_K1`, `_K2` (fa745951fc) and outputs `_real` (2aefb4ab5c); `NEEDS.md`. About 20 s of compute in total.

## Part A: the map (full rows with sources in MAP.md)

| # | test | status | the record's word |
|---|---|---|---|
| 1 | a0 / BTFR zero point at z 1-3 | DONE BUT NOT DIAGNOSTIC on disk; clean deep rotators NEED DATA | form B 0.00 dex (a0 constant; AZT1); DOES NOT SEPARATE from LCDM's +0.23 under Lambda (L189Z1); MUSE-DARK's published rise against the law (row 26); RC100 ~3 sigma against non-evolving haloes |
| 2 | Milky Way K_z (DR4) | DONE BUT NOT DIAGNOSTIC | KZD1 NO VERDICT for form B, LEVEL against LCDM's predicted halo; no vertical statistic separates them (written before the data) |
| 3 | Milky Way outer slope (DR4) | DONE | MWB1 NOT DIAGNOSTIC; LFL1 LEVEL / LEVEL; OCR1 LEVEL (FRAGILE), tracers disagree; MWD1 NO VERDICT (DISTANCE SCALE) |
| 4 | EFE: satellites vs isolated dwarfs | DONE | rows 35 NO POWER, 36 FAILS, 37 PASSES; XF1 FAIL / FAIL; MVG1 B FAILS ON THE HOSTED ROWS (MOVE); CFG393 NON-DISCRIMINATING; the frame question is open |
| 5 | tidal dwarf galaxies | DONE | CFG936 NOT DIAGNOSTIC (BELOW THE LAW), ROBUST: six TDGs 0.69 / 0.73 dex below the law, at Newton |
| 6 | RAR residuals vs properties | DONE in part (AF1, plain law: no SPARC survivor); OPEN AND RUNNABLE ON DISK on the exact grader: **run in Part B** | below |
| 7 | bar pattern speeds | DONE BUT NOT DIAGNOSTIC | CFG560 NO FRICTION SIGNAL, does not separate; h29: MaNGA R tracks its own error |
| 8 | lensing to 1 Mpc | DONE | G11a FAILS for form B and the unfitted LCDM comparator; host-free head to head not separated |
| 9 | open-cluster tail asymmetry (D1) | DONE BUT NOT DIAGNOSTIC; DR4 members NEED DATA | h39: leading tail richer in every list, significance and size not robust; no form B number (owner, 2026-11-28) |
| 10 | outer halo globulars (D1) | DONE | D10: AQUAL excluded in all 18 cells, no finite L* beats Newton; G6 PASSES (form B by construction) |

**Where the adopted theory gives Newton** (said plainly, rows 9-10 and 4): open clusters (screened at the parsec scale
on rule 5's "no charge" reading; no number computed), Pal 5 under MOVE, the outer globulars as far as L* is set by them,
and every swept hosted dwarf under MOVE. Wide binaries are Newton (G2 FAILS, G15 NOT DECIDED).

## Part B: SPARC residuals against galaxy properties (175 galaxies, the grader's own sample)

**Known answers.** K3: the grader reproduces PD1's base rms 0.05605 / 0.05583 exactly: PASS. K1: shuffled properties,
0 of 33 Holm-significant on each footing: PASS. K2: a planted 0.05 dex per standard deviation is recovered on E0 for
P1-P7 and M1-M3 on both footings; for M4 (quality flag) it is not (p 0.23 / 0.22), because the real residual already runs
the other way (rho -0.39).

**Words per property** (E0 = form B's exact field at fixed Upsilon 0.50, PREDICTION; A0 = the bare law, PREDICTION;
EB = the grader's best Upsilon per galaxy, FIT, reported beside; rho canonical / alt; Holm over 33 per footing):

| property | E0 rho (p) | A0 rho (p) | EB rho (FIT row) | word, canonical / alt |
|---|---|---|---|---|
| P1 log SBdisk | +0.146 (0.056) / +0.168 (0.026) | +0.223 (0.0036) / **+0.242 (0.0017, Holm)** | **+0.269 / +0.292 (Holm)** | DOES NOT CORRELATE AT THIS POWER / CORRELATES BEYOND ERRORS (A0) -> **NOT DECIDED (FOOTINGS DIFFER)** |
| P2 gas fraction | +0.019 / -0.011 | -0.057 / -0.090 | -0.148 / -0.210 | DOES NOT CORRELATE AT THIS POWER, both |
| P3 log Rdisk | +0.022 / +0.038 | +0.040 / +0.060 | -0.043 / +0.036 | DOES NOT CORRELATE AT THIS POWER, both |
| P4 log L36 | +0.027 / +0.054 | +0.093 / +0.123 | +0.103 / +0.168 | DOES NOT CORRELATE AT THIS POWER, both |
| P5 Hubble type | -0.116 / -0.141 | -0.184 (0.016) / -0.212 (0.006) | **-0.266 / -0.313 (Holm)** | DOES NOT CORRELATE AT THIS POWER, both (the FIT row is Holm-significant) |
| P6 satellite vs field (32 vs 99) | +0.031 / +0.039 | +0.032 / +0.040 | -0.012 / +0.038 | DOES NOT CORRELATE AT THIS POWER, both; sign ABOVE the field (E0 median difference +0.004 / +0.011 dex) |
| P7 group log M_h (154) | +0.036 / +0.061 | +0.086 / +0.113 | +0.032 / +0.101 | DOES NOT CORRELATE AT THIS POWER, both; sign positive |
| M1 inclination | +0.008 / +0.017 | +0.041 / +0.049 | +0.161 / +0.141 | NO MEASUREMENT CORRELATION, both |
| M2 log D | +0.027 / +0.036 | +0.036 / +0.048 | -0.037 / +0.001 | NO MEASUREMENT CORRELATION, both |
| M3 Hubble-flow distance | +0.141 / +0.137 | +0.116 / +0.114 | -0.026 / -0.023 | NO MEASUREMENT CORRELATION, both |
| M4 quality flag | **-0.392 / -0.396 (Holm)** | **-0.396 / -0.397 (Holm)** | **-0.270 / -0.304 (Holm)** | **MEASUREMENT CORRELATION**, both (Q = 3 curves sit low); not physics |

**Intrinsic scatter of per-galaxy mean residuals beyond the measurement errors** (velocity, distance, inclination;
median sigma_i 0.110 dex): E0 s = 0.140 [0.120, 0.156] / 0.140 [0.120, 0.157] dex; A0 0.138 / 0.138; EB (one Upsilon
fitted per galaxy) 0.064 [0.033, 0.085] / 0.071 [0.041, 0.092]. At fixed Upsilon the scatter carries the spread of
stellar M/L, which neither side's prediction fixes here, so s gets no word. Beside it, FROM THE LITERATURE (PROVISIONAL),
not comparable as a word (point-level, not per-galaxy): LCDM simulations' intrinsic RAR scatter about 0.06-0.08 dex
(Stone and Courteau 2019); abundance-matching mocks over-predict the scatter (Desmond 2017).

**Sensitivity, no word** (Q <= 2, Inc >= 30 deg, 153 galaxies): Holm-significant are M4 on E0 / A0 (-0.26 / -0.27, Q 1
against Q 2), P5 on EB (both), and P1 on EB (alt only). P1 on A0 drops below Holm on both footings.

**Reading, against the predictions frozen in D2.**
- **Bare law:** predicted no correlation with P1-P5: four of five read DOES NOT CORRELATE; surface brightness on A0 reads
  CORRELATES on alt (canonical p 0.004, not Holm), with the sign form B's exact field predicts for the bare law's misses
  (low surface brightness low). Predicted a negative sign for satellites and richer groups: both signs come out positive,
  not significant (satellite offset +0.004 / +0.011 dex; CFG393 found +0.03). This cuts against the bare law's
  external-field effect at low power; it is not a measured absence (the K2 plant at 0.05 dex per sd is recovered).
- **Form B:** predicted no correlation of E0 with P1-P5 beyond errors: none is Holm-significant. E0 still leans with
  surface brightness (+0.15 / +0.17, p 0.056 / 0.026), weaker than A0's; the exact field takes out part of the trend,
  not all. On P6 / P7 form B's prediction is not fixed (frame question); a large negative offset (HSG2's reading L,
  members losing their boost) does not appear: satellites sit +0.004 / +0.011 dex from the field at fixed Upsilon.
- **The FIT row (EB):** with one Upsilon per galaxy, residuals rise with surface brightness and fall with Hubble type
  on both footings (Holm). The grader's per-galaxy Upsilon absorbs a galaxy's level, so this is a pattern in the
  grader's fits, not a prediction's miss. One candidate, not tested: the best Upsilon sits at a grid end (0.30 or 1.20)
  for 59 / 61 of the 175 galaxies (canonical / alt), where the fit cannot absorb the level.
- **LCDM:** no per-property prediction is stated in the record or was found in one search; nothing here grades LCDM.
  The record's LNG1 line stands beside: DMO haloes fail the RAR scatter, DC14 feedback passes it.
- **Measurement:** the quality flag carries the strongest correlation in the table (-0.39 / -0.40); inclination,
  distance and distance method carry none at this power.

## Part C (NEEDS.md)

Data not on disk: (1) clean deep-MOND rotators at z about 2-2.5 and MUSE-DARK's per-galaxy curves (the record: one clean
point at +-0.13 dex decides at 20:1; 0 on disk); (7) pattern speeds with bar lengths free of h29's systematic; (9) Gaia
DR4 tail members with one common selection (the bare law's static asymmetry, about 1e-3, is out of reach; form B is
Newton there); (10) more distant globulars with deep profiles (tests the screen, not form B against LCDM).

## What cuts against each side (both lists from the map and Part B)

| against the framework | against LCDM |
|---|---|
| MUSE-DARK's a0 rise (row 26); BTFR proxy +0.64 dex at high z | RC100's ~3 sigma trend against non-evolving haloes |
| row 36 FAILS; under MOVE rows 35, 37 fail by over a dex | DMO haloes fail the RAR scatter (LNG1); only DC14 feedback passes |
| TDGs 8.8 sigma below the bare law; form B's debris rule is not fixed | the DR4 RR Lyrae curve rises where LCDM's predicted halo falls (LEVEL) |
| G11a FAILS beyond 0.5 Mpc | the unfitted LCDM comparator FAILS the same KiDS profile |
| outer globulars exclude the unscreened law; form B passes by construction | open-cluster tails lean leading in every list (not robust; shared with form B) |
| Part B: satellites and richer groups show no external-field sign (bare law; low power); A0 trends with surface brightness on alt | Part B: nothing (no LCDM prediction per property to grade) |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
