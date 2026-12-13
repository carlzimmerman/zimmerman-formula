# QW12_SHARE_NINE — report

**Words.** Arm C (one number in the CMB and the halos): **ONE-NUMBER-FAILS** on both footings.
Arm L (a separate halo share, cosmic held at 5.41): **LOCAL-SHARE-MOVES-ROWS** — G13a only;
G11a gets worse; G0b stays FAILS on delivery; conservation line S FAILS.

Criteria 9434b31f12 (committed alone first). Departures D1-D4.

## G14 — Planck 2018 Plik-lite v22 (record scorer, read-only), omega_cdm = X omega_b, omega_b fixed (BBN), profiled h, n_s, ln A_s

| X | canonical Delta chi2 | alt Delta chi2 | word |
|---|---|---|---|
| fit ratio (5.4096 / 5.4123) | 0 (chi2 581.00) | 0 (580.48) | control |
| 7.0 | +908.9 | +900.2 | FAILS / FAILS |
| 8.0 | +2172.6 | +2159.6 | FAILS / FAILS |
| 8.9683 | +3735.7 | +3719.0 | FAILS / FAILS |
| 9.8998 | +5451.7 | +5432.0 | FAILS / FAILS |

Line Delta chi2 <= 6.18. Report only, omega_b also free: +294 / +297 at X = 7, +1690 / +1700 at 9.90,
with omega_b pulled to 0.0204-0.0181, outside the BBN window. The best h runs to 0.57-0.43.
K1 known answer exact; K2 classy at the record fit 585.813 / 585.429 vs record 585.784 / 585.398;
T1 DETECTED.

## G13a — QW10 chain, H-Z combined, bar |L| <= 0.055652 in both h cells (footing-identical profile)

| X | native tail (h 0.672 / 0.686) | tracking shape |
|---|---|---|
| 5.41 | +0.228 / +0.241 FAILS | +0.182 / +0.196 FAILS |
| 7.0 | +0.114 / +0.127 FAILS | +0.085 / +0.099 FAILS |
| 8.0 | +0.056 / +0.070 FAILS | +0.034 / +0.047 **PASSES** |
| 8.9683 | +0.007 / +0.020 **PASSES** | -0.011 / +0.002 **PASSES** |
| 9.8998 | -0.036 / -0.023 **PASSES** | -0.050 / -0.037 **PASSES** |

K3 L0 exact; T2 (share in Mfair only) DETECTED: the move comes entirely through f_c at R200.

## G11a — FBR1 grader, outer cold mass rescaled (law untouched inside x_set)

| X | canonical chi2/48 | alt chi2/48 | word |
|---|---|---|---|
| 5.41 | 546.7 (K4 exact) | 549.0 (K4 exact) | FAILS / FAILS |
| 7.0 | 743.5 | 753.0 | FAILS / FAILS |
| 8.0 | 940.9 | 954.9 | FAILS / FAILS |
| 8.9683 | 1186.1 | 1204.6 | FAILS / FAILS |
| 9.8998 | 1472.3 | 1495.2 | FAILS / FAILS |

The G1M group's excess (+0.077) closes near X = 7, but G200/G300 go negative (-0.15/-0.20 dex at
9.90) and G3M's overshoot grows from -0.67 to -0.92 dex. More outer cold mass overshoots the galaxy
lensing. T3 DETECTED.

## G0b

Clause 1 (conservation) passes at X >= 8.9683 (canonical) / 9.8998 (alt). Clause 2 (the action's own
clock flow delivering the charge, QW7D_G0B_PHASE) does not read the share and stays 39.2x / 42.7x
short. G0b stays FAILS.

## Conservation line S (Arm L)

A halo share above the cosmic one needs cold mass beyond the fair share at turnaround:
+48% at 8.0, +66% at 8.97, +83% at 9.90. No mechanism on record supplies it (two-fluid, hydrostatic,
polytrope, RCM1). **S FAILS.**

## Tally (per footing; rows not reading the share carried)

- Arm C, X >= 8: G13a PASSES, G14 FAILS, G11a worse, G0b FAILS. Net 10/17: no gain.
- Arm L, X_L 8.97-9.90: G13a PASSES, nothing else moves; 11/17 at the cost of a second fitted
  constant and an unsupplied cold excess (S FAILS).

The share cannot be the lever. It is the CMB's omega_cdm/omega_b, fixed to 1% by the peak heights;
and the galaxy-scale lensing (G11a) already has too much outer mass at 5.41. Only cluster outskirts
want more.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
