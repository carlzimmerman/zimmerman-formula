# L189Z1 RESULT: form B's own BTFR zero point at z = 2.0 to 2.5

2026-12-03. Criteria `FROZEN_CRITERIA.md` (e43d0b1e82, committed alone before any script or number). Run
`l189z1.py` -> `l189z1.out` / `.json`; wrong twin `l189z1.py --twin T1` -> `l189z1_T1.out` / `.json`; independent
second path `l189z1_check.py` -> `l189z1_check.out` / `.json`. About 25 s of compute. Footings canonical / alt, never
pooled. kappa = 1/2 FITTED. Adopts nothing. No data are used: this is the number form B predicts, not a test of it.

## 1. The answer

**Form B keeps no retained halo around these galaxies, and every target is measured inside its third caustic. Form B's
zero point at the targets is therefore the law's own: Delta = 0.00 dex exactly under a cosmological constant, on both
footings (|Delta| < 4e-16 at every corner). The L189 correction (+0.2 dex in mass) does not exist in the adopted form.**

- Why: rule 6 says that in a system slower than v*(z) the cold component is "the law's own halo, unscaled" inside R_3.
  L189's 3e11 Msun halo was a separate clustering component from route E's cold sector, which was retired on
  2026-11-01. Adding it on top of the law would count the cold component twice.
- Every target corner is slower than v*(z) (v_L 21 to 138 km/s against v* 175 to 311 km/s), so rule 6 applies, not
  the hot rule (check M1).
- Every target corner lies inside R_3: r / R_3 = 0.16 to 0.38 (M0717-02064 at z 2.07), 0.08 to 0.12 (A1689B11),
  0.16 to 0.37 (M1149-00683), 0.05 to 0.23 (SL2S 0217); at most 0.56 when the targets are moved to z = 2.5.
- With DESI DR2's evolving dark energy, a0(z) = kappa c sqrt(G rho_DE(z)) falls, so form B's zero point moves
  **down**, away from LCDM:

| target | z | Delta, DESI centre [68 % envelope] | dlog V at fixed M_b | dlog M_b at fixed V |
|---|---|---|---|---|
| OLAS M0717-02064 | 2.07 | -0.069 [-0.107, -0.031] | -0.009 to -0.014 | -0.025 to -0.047 |
| A1689B11 (control) | 2.54 | -0.101 [-0.156, -0.048] | -0.004 to -0.008 | -0.008 to -0.020 |
| OLAS M1149-00683 | 1.68 | -0.039 [-0.066, -0.015] | -0.006 to -0.008 | -0.017 to -0.029 |
| SL2S 0217 | 1.844 | -0.053 [-0.083, -0.023] | -0.002 to -0.010 | -0.004 to -0.034 |
| any target moved to | 2.5 | -0.098 [-0.152, -0.046] | | |

Delta is the same on both footings to 4 decimals (it is log of a0(z)/a0(0) inside R_3); the V and M columns span the
ledger's corners and both footings. Sign convention: positive = faster than the local law (LCDM's direction).
Under Lambda all three columns are 0.0000.

## 2. The frozen words

The frozen statistic takes the largest form-B Delta over the in-window targets AND over a grid of discs at z = 2.5
(log M_b 8 to 10.5, measured at 1 to 8 kpc, r_e = r / 2.5), against LCDM's lower edge +0.23 at z = 2.5.

| footing | case | form B Delta range | gap to LCDM +0.23 | word vs LCDM | word vs a0 ~ H(z) (+0.576) |
|---|---|---|---|---|---|
| canonical | Lambda | -0.113 to +0.069 | 0.161 | **DOES NOT SEPARATE** | SEPARATES |
| canonical | DESI centre | -0.130 to +0.010 | 0.220 | **SEPARATES AT 0.10 ONLY** | SEPARATES |
| canonical | DESI upper edge | -0.121 to +0.041 | 0.189 | **DOES NOT SEPARATE** | SEPARATES |
| alt | Lambda | -0.179 to +0.039 | 0.191 | **DOES NOT SEPARATE** | SEPARATES |
| alt | DESI centre | -0.198 to -0.023 | 0.253 | **SEPARATES AT 0.10 ONLY** | SEPARATES |
| alt | DESI upper edge | -0.188 to +0.009 | 0.221 | **SEPARATES AT 0.10 ONLY** | SEPARATES |

Zero-point word, both footings: **FORM B ZERO POINT = 0.00** (Lambda, every in-window target corner).

**What drives the "DOES NOT SEPARATE" words is the grid, not the targets.** Beyond R_3, XJ1's junction adds the rest of
the Lagrangian share (X = 59.5 M_b in XJ1's code) in the reference's NFW shape, and for a 10^9 Msun disc measured at
8 kpc (r_e 3.2 kpc, beyond R_3 = 5.95 kpc) that pushes Delta to +0.069 / +0.039. Low-mass discs beyond R_3 can also go
the other way (-0.11 / -0.18 at 10^8 Msun, 8 kpc). The real targets never reach R_3. Read on the four targets alone:

- Lambda: Delta = 0.00, gap 0.23: SEPARATES AT 0.10 ONLY on both footings (the same 0.23 PAPER14 v2 already had; the
  three-galaxy 0.10 dex funnel separates, one galaxy at 0.13 dex does not).
- DESI centre: Delta -0.07 (M0717) to -0.10 (A1689B11), gap 0.30 to 0.33: SEPARATES on both footings.
- DESI upper edge: -0.03 to -0.05, gap 0.26 to 0.28: SEPARATES.

These target-only readings are information; the frozen words above are the lane's words.

**So the funnel still separates form B from LCDM, for the galaxies it is meant for, and better than the L189 note
feared. The gap is no smaller than PAPER14 v2's 0.00 vs +0.23, and it widens under DESI. It does not separate for
large, diffuse low-mass discs measured beyond their own R_3, where form B's layout (not the law) sets the speed. A
target selection that keeps r_meas < R_3 (about 2.6 / 3.9 / 6.0 / 8.9 kpc at log M_b 8 / 8.5 / 9 / 9.5, z = 2.5)
keeps form B's zero point on the law.**

## 3. Checks and twins

`l189z1.out`: 10 of 11 checks pass.

- K1 XJ1 reader = shell file R_3 (21.6455 / 21.6232 kpc): PASS. K2 inside R_3 Delta = 0 (9.6e-17): PASS. K3 R_3 -> inf
  is the law, R_3 -> 0 is the pure reference: PASS. K4 inversion exact: PASS. K-D DESI envelope at z = 2 = -0.0992 to
  -0.0288 (draft -0.099 to -0.029): PASS. K-H log E(2.5) = +0.576: PASS. M1 all slower than v*: PASS.
- **K-L FAILS.** The frozen rebuild of LCDM's emergent band (DM14 and D08, 1e11 and 1e12 Msun, dlogc +-0.11) gives
  +0.096 to +0.580 at z = 2.5, not PAPER14's +0.23 to +0.46. As frozen, the lane uses PAPER14's +0.23. Information:
  DM14 at 1e12 alone gives +0.200 / +0.328 / +0.464 (dlogc -0.11 / 0 / +0.11), so PAPER14's centre and upper edge are
  that line and its lower edge is not reproduced here (0.200 vs 0.23). **If LCDM's lower edge is the 1e11 Msun or D08
  value (+0.10), no form-B reading separates at these funnels, the old 0.00 vs LCDM included.** That is a question
  about PAPER14's LCDM band, not about form B; it is flagged for the owner.
- Independent second path (`l189z1_check.py`: quadrature disc mass, NFW rebuilt from stored X, r_s, r_ta, R_3,
  root-found a0, own DESI interpolation): 696 comparisons, worst difference 6e-15 dex: PASS. It reads XJ1's layout
  numbers from the main run, so it checks this lane's arithmetic, not XJ1's shells.
- Twins: T2 (L189's retired halo, 3e11 Msun NFW on top of the law, 1e10 Msun disc at 3 kpc, z 2.5) gives dark fraction
  0.40 inside 3 kpc (L189: 0.38) and Delta +0.555 / +0.513: BITES (L189's own +0.2 dex in mass was an under-count;
  with the law's amplification at that radius the retired halo would have closed most of the gap to LCDM). T3 (mutated
  inversion) fails K4 by 0.37: BITES. T1 (R_fold in place of R_3) moves no target Delta (0.0 dex; every target is
  inside both radii): at these targets the layout cannot be told from the law. It moves the grid by up to 0.147 dex and
  turns the Lambda words to SEPARATES AT 0.10 ONLY: BITES on the grid.
- C6 (XJ1's literal cap inside R_3): identical to B6 at every target corner (the law's phantom at the targets' radii is
  below X).

## 4. What this does not cover

No external-field term (rule 4 as written has none); the layout geometry (R_3, X, the reference) is XJ1's, built with
constant a0, and only the law's a0 moves under DESI; the disc is an exponential with a spherical-equivalent g_bar.
Measurement errors (inclination, Dv/2, lensing, gas mass) are the funnel's budget and are not in the zero point. Rule 6
is a rule, not derived; R_3 is FLD1's shell construction, not derived from the action. Not deposited; no Lean
certificate was made (none is owed until a deposit).

kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
