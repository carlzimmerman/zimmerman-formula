# K2B1 frozen criteria: a blind, independent implementation of candidate rule K2 (NOT ADOPTED)

Written 2026-11-19 BEFORE any K2 or baseline number was compared with data. Hash in `FROZEN_SHA256.txt`. Amendments go in
`AMENDMENTS.md` before the comparison they affect. kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a
particle. Not theory closed. Nothing here edits the scorecard; nothing is committed. The lane is blind to every other K2 lane (it read
only the brief's one-paragraph rule, ESH1, CAG2, OCS1's route, ZN1 / ZN3 / ZN4 code and the X-COP inputs). It is NOT blind to ESH1's and
CAG2's published baseline results (those are its known answers).

What was run before freezing (model only, no data): `k2_unit.py` on five synthetic clusters. It showed the K2 identity holds
(f(r_ta) = X Mbt to 1e-14), one root per call, footing independence, r_ta / R2 about 5.4 (inside the zoom edge for those clusters), and
that K2 raises the total mass at R500 by about +0.07 dex for Mg500 3e13-2e14 and +0.14 dex at Mg500 1e13 against the record's zn1_fn.
That model-only size informs the hand estimate below.

## The rule as implemented (my choices, from the brief's text and the record)
- **M_b,tot**: the record's Mbt: measured gas (beta 2/3, r_c 0.15 R500, normalised to Mg500 at R500, slope 2.777 beyond R500) x (1 + f*),
  counted inside the self-consistent turnaround radius (X73's `_gc2_ext`). Reason: it is the record's own "all baryons inside the patch"
  count, the one its fair share X Mbt (pp["Mfair"]) is built on; I add nothing (no cosmic-fraction top-up).
- **r_ta**: the record's X30 `r_ta_com(Mbt) / (1 + z)` with X73's native replacements (overdensity 5.55 on the native background), as
  OCS1 / ESH1 / CAG2 / XH1 all use.
- **X** = NAT_RRAT (native (Om - Ob) / Ob, 5.27); f_c = X / (1 + X).
- **Zoom profile**: ZN3's mass-interpolated shape `zn1_shape(log10 M2, z)` on ZN4's table (`zn4_shapes.json`, the record chain's table),
  nearest snapshot, m(x) = M(< x R2) / M2.
- **R2**: the zoom halo's own 200c radius, R2 = (3 M2 / (4 pi 200 rho_c(z)))^(1/3), rho_c(z) on the record's F3 background (as zn1_m200_fs).
- **Normalisation**: solve f_c M2 m(r_ta / R2) = X Mbt for M2 (brentq on log10 M2, bracketed on a 151-point grid in [10, 17.5]; the first
  sign change; multiple sign changes are counted and reported).
- **Beyond the zoom edge** (only if r_ta > x_edge R2): m continues as m_e (x / x_edge)^s with s the record's own 8-point edge slope
  (the same s ZN1 uses for rho_e). No other tail.
- **Cold mass**: f(r) = f_c M2 m(min(r, r_ta) / R2): flat beyond r_ta (the record's truncation).
- **Footing**: the zoom profile takes no a0; both footings (canonical a0 9.3603e-11, alt 1.132e-10) are run and must agree to 1e-6.
- Everything else is the record's form B unchanged: Newtonian lensing of baryons + cold dark energy, projected with the record's
  `project_floor` / `dsig_from_sig`. K2 replaces only `zn1_fn` (installed into OCS1's module namespace by `k2_core.install`).
- Brackets inherited from ESH1 / CAG2 run on K2 as on the baseline. ESH1's "OTA1 rule" bracket wraps whatever zn1_fn is installed;
  on K2 it is an identity whenever the record's fair-share R200 exists (K2 already holds X Mbt at r_ta) and is reported as such.

## Baseline
The record's predictor via OCS1's `ocs1_formb.py` (zn1_fn, "fs" mode, ZN4 shapes), graded by ESH1's and CAG2's own grader text, exec'd
read only with only two edits (install hook; output paths into this folder). X-COP by `k2b1_xcop.py` (CS2's X-COP block + XH1's read).

## Graded keys and words (all cells f* {0.034, 0.0615}; ESH1 / CAG2 also h {0.672, 0.686}; both footings)
(a) **ESH1 HSC** (H-Z combined primary; H-A cross-check): ESH1's bands (anchor 0.5-1.4, outer 1.9-3.05 h70^-1 Mpc), statistics and words
    unchanged: shape A = L_out - L_anc and level L_out; PASSES |Z| <= 2 and sigma <= 0.12; STILL FAILS Z > 2 and >= +0.12; FAILS LOW
    Z < -2 and <= -0.12; NO VERDICT otherwise (no power; or over 2 with offset < 0.12); cells must agree else NO VERDICT (cells disagree).
(b) **CAG2 per-cluster lensing masses**: S1 LoCuSS, S2 CCCP, S3 CLASH, S4 XXL; L_S = log10(sum M_lens / sum M_pred), bootstrap sigma,
    CAG2's words unchanged.
(c) **X-COP** (the record's X-COP key, ZN1 / ZN4 `xok`): mean of d = log10(M_HSE / (M_b + M_cold)) over the 12 clusters x 5 radii
    (x <= 0.7); PASSES when |mean| <= 0.05 dex and rms <= 0.10; FAILS LOW (mean < -0.05) / FAILS (mean > +0.05) / FAILS (rms) otherwise;
    the f* cells must agree.
**K2 overall word**:
- **PASSES**: ESH1 H-Z combined level AND shape PASS, S1 / S2 / S3 each PASS (S4 may be NO VERDICT), and X-COP PASSES.
- **STILL FAILS**: ESH1 H-Z combined level is still STILL FAILS (the gap K2 targets is not closed), whatever else.
- **TRADES (a STILL FAILS)**: ESH1's level no longer fails but any key with power that the baseline passes now fails (S1-S3 FAILS LOW
  or NO VERDICT "over 2, offset < 0.12" counts as a break only if FAILS LOW; X-COP FAILS LOW / FAILS). Reported as STILL FAILS with the
  failing key named.
- **NO VERDICT**: otherwise (cells disagree on ESH1's level, or ESH1 no power).
- **FRAGILE** flag: any of ESH1's or CAG2's frozen brackets (equal weights, OTA1 rule, reduced shear off, dz cluster dropped, gas x 10^{+-0.04};
  CAG2 measured stars, gas x 10^{+-0.04}, median L_i) flips a key word that decides the overall word.

## Hand estimate (before any graded number)
K2 lifts form B's total mass at 0.5-3 Mpc by about +0.07 dex for massive clusters and +0.10-0.14 for the eRASS1 / low-gas end.
- ESH1 H-Z combined level: +0.24 -> about +0.14 to +0.17 (Z about 5): **STILL FAILS** (gap shrinks, not closed). Shape: PASSES (A moves < 0.03).
- CAG2 S1 / S2: +0.015 -> about -0.055 (sigma 0.016-0.020, Z about -3): **NO VERDICT (over 2, offset < 0.12)**, not FAILS LOW. S3: about -0.08,
  NO VERDICT or PASSES. S4: about 0.00, NO VERDICT (cells) or PASSES.
- X-COP: +0.013 / +0.005 -> about -0.06 / -0.07: **FAILS LOW** (line 0.05).
- Overall: **STILL FAILS** (ESH1 level), with X-COP likely broken too.

## Known-answer checks (must hold before any K2 word is read)
- KA-E: the baseline through this runner reproduces ESH1's H-Z combined L_out range +0.225 to +0.252 (each end within 0.002) and its words.
- KA-C: the baseline reproduces CAG2's LoCuSS L_S range +0.005 to +0.029 (each end within 0.002) and its S1-S4 words.
- KA-X: the baseline reproduces ZN4's stored X-COP mean / rms (+0.0129 / 0.0750 at f* 0.034, +0.0052 / 0.0739 at 0.0615) within 1e-3.
- K-ID: K2's f(r_ta) = X Mbt to 1e-9 (relative) on every call (asserted in the unit test; the summary reports roots and edge extensions).
- K-FOOT: alt = canonical to 1e-6 for K2 and baseline.
If KA-E, KA-C or KA-X fails, the K2 words are NOT DECIDED until the runner is fixed (an amendment).

## MUTATE (must bite)
K2 with the charge placed at r_ta / 2 (f_c M2 m(r_ta / (2 R2)) = X Mbt; truncation still at r_ta). Must move ESH1 H-Z combined L_out
(central cell canonical, f* 0.034, h 0.672) by > 0.05 dex, and X-COP mean (f* 0.034) by > 0.02. If it does not bite on ESH1, the K2 word
is NOT DECIDED (the implementation is not what decides the level).

## Limits stated in advance
- K2 is implemented from one paragraph; another reading of M_b,tot (e.g. a cosmic-fraction baryon count of the patch) would give a
  different and larger normalisation. Only the record's Mbt is graded.
- X-COP is a hydrostatic key (not lensing); it is graded because the brief asks for it and the record uses it.
