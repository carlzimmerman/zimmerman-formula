# RPS1 COMBINATIONS: which data combinations constrain each parameter, between regimes

2026-12-02. Every number is copied from a committed lane (commit beside it; inventory made read-only by an Opus agent and
spot-checked by the lead against QAC1, KAP1, RGK1, X27, DR4HIS1 and the scorecard). Nothing new is measured here.
Footings canonical / alt, never pooled. kappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED. Adopts nothing. Where a lane
gives one combined error it is quoted as given; most lanes do not split stat and sys.

The gate each line becomes is in `rps1_gates.json` (id in brackets). Flags: PH = post hoc or not blind TEST lane; NE =
not evaluated (no registered label); NP = scorecard placed NO POWER by the owner; R6 = superseded by rule 6 in form B as
adopted (the stiffness need not keep the cold part out, rule 6 places it).

## kappa (A1)

| combination | numbers | commit | gate |
|---|---|---|---|
| DR4 Milky Way curve (39 bins, self-built) alone | kappa envelope 0.4675-0.7350 / 0.3875-0.6075; best 0.580 / 0.4825 at the central stellar mass; stellar mass dominates | cd92a86e87 | [KDR4_kappa] |
| DR4 quasar glide g_R vs the law at R0 | 2.668 +- 0.120e-10 against form B bands 1.889-2.199 / 1.982-2.299 (d 3.92 / 3.08, EXCLUDED); LCDM's predicted halo d 1.25; red team (post hoc): the glide is 20-28 % above every direct V_c^2/R0 | 6c969a0b2c, 7e57664522 | [QAC1_glide] |
| Between regimes: the two DR4 Milky Way numbers together | the glide and the self-built curve disagree with each other at 2.7-3.9 sigma for every model (QAC1 red team); a kappa that serves both exists only if both are taken at face value | 7e57664522 | the scan's kappa block |
| SPARC (145-175 curves, exact field) | PASS at kappa = 1/2, rms 0.054-0.056 dex, both footings; no per-footing kappa error on the record | FINAL_THEORY_2026_11_07 | not a gate (no sigma per footing) |

## a0(z) tracking exponent s (A2) and rho_DE(z)

| combination | numbers | commit | gate |
|---|---|---|---|
| BAO + SN native ruler vs high-z kinematics (CFG689) | sqrt X = a0(z)/a0(0): 0.913 [0.762, 1.027] at z 1; 0.909 [0.325, 1.212] at z 2.33; AT2: all 52 cells BLOCKED | 6c064b83a3 | none (no deciding sample) |
| DESI DR2 Lya AP (AZ2R) | FLAT HOLDS / EXPANSION-MODEL DEPENDENT; separates nothing from LCDM | 5a9df62e07 | none |
| MUSE-DARK a0(z), 0.5 < z < 1.3 (MDZ1) | slope 0.43 +- 0.08 per unit z against a flat law; NO VERDICT / NO VERDICT (brackets span both words) | 7ee90e5edc | none (lane word NO VERDICT) |
| ALMA GS4_24110 (GS4P1), UDS16442 (UDS1) | NO VERDICT; CONSISTENT under every law incl. Newton | DOI 10.5281/zenodo.24641502; 39639e70c5 | none |

With w = -1, rho_DE is constant and s does nothing; s bites only through an evolving w (DESI w0 wa) and a powered a0(z)
sample. **s is UNTOUCHED by the record.**

## The share X (A3)

F1A: omega_d / omega_b = 5.410 / 5.412 (fitted to the CMB, 215ea5a09c); CO2: DESI f sigma8 chi^2 1.95 / 2.14 PASS, PR4
CMB lensing 0.9928 +- 0.0239 PASS (de7a30a041). No per-footing sigma on X is on the record. **X is not a gate here**
(fitted; the growth rows enter as a fixed-point gate [Growth_CMBlens]).

## mu_K (A4): the between-regime wall

| combination | bound | commit | gate |
|---|---|---|---|
| BBN stiff phase (Delta N_eff <= 0.5 at 0.1 MeV) | mu_K >= 8.890e6 / 8.889e6 per Mpc | KQ1 criteria; FLH1 44b0e1f650 | [BBN_muK] |
| Lyman-alpha forest (dust sound speed <= 13 km/s at z 2) | mu_K >= 17.0 per Mpc | FLH1 | [Forest_muK] |
| KiDS hosts (stiffness alone keeps the cold part out) | mu_K <= 0.063 per Mpc | FLH1 | [KiDS_host_muK] R6 |
| Galaxy capture at turnaround (QX3 g3) | mu_K <= 79.43 per Mpc | KQ1 criteria | [Capture_muK] R6 |
| v3s's own statement | mu_K < 0.1 per Mpc | AX1 v3s criteria line 8 | the adopted point's value |

This is the record's "one length" (JCL1 section 5.2): cosmology wants the dust stiff-free (large mu_K), galaxies want it
kept out (small mu_K); the constant-mu window is EMPTY by +8.15 dex (FLH1).

## L* (A5): Solar System vs outer globulars vs wide binaries

| combination | numbers | commit | gate |
|---|---|---|---|
| Outer globulars (law visible) | L* >= 21.682 / 22.849 pc (one-sided; dwarfs add no upper bound once the shortfall is supplied, X27) | 5977c2445f | [OuterGC_Lstar] |
| Cassini Q2 (Park 5.2e-27 s^-2, Hees 9.0e-27), planets, gamma | PASS for L* 24-90 pc: margins >= 2.80e7 / 3.30e7 inside Park; Mars 0.173 of its bound; not graded below 24 pc or above 90 pc for form B; the bare law (L* = 0) fails Q2 by 7.70x / 8.83x (ARA1) | 8c5703da06; 704b42a377 | [Cassini_Q2_Lstar] |
| Gaia DR4 wide binaries | gamma-hat 1.1375 +- 0.0475 / 1.1575 +- 0.0487 (sigma_fit); sigma_tot 0.0515 / 0.0526; form B's registered row 1.000 at z +2.67 / +2.99, "between 2 and 3 sigma_tot, not a kill"; NO LABEL (sigma_sys(b) owed) | 6b9f2775a3 | [WB_DR4] NE |

## Slip eta (R5): lensing against dynamics on the same systems

| combination | numbers | commit | gate |
|---|---|---|---|
| KiDS-1000 isolated lenses vs the law's dynamical prediction (V3W W3) | A = 1.129 +- 0.206 / 1.035 +- 0.187 (R <= 0.31 Mpc); record: power weak | ee4210e959 | [W3_slip_gal] |
| CLASH lensing vs X-COP hydrostatic (HL3) | +0.05 dex in shared bins, band 0.10 dex | b8eb8fed24 | [HL3_slip_cl] |
| Same-object lensing + kinematics (eta directly), E_G | **no lane** (PREDICTIONS_2026_11_07.md:101-102) | - | MISSING |

SLP1's "slip key" keys the dust stiffness on the frames' relative Lorentz factor; it is not a gravitational slip and
enters no gate here.

## Rule 6: k and the junction (R1, R2)

| combination | k = 1 | k = 2 | k = 3 | commit | gate |
|---|---|---|---|---|---|
| Forest, flux level (XJ1) | NO VERDICT / FAILS (frozen) | HOLDS / HOLDS (A5, PH) | HOLDS / HOLDS (A5, PH; blind XJ1R holds, fragile) | 61881e27d4 | [Forest_flux_k1], [Forest_flux_k23] |
| Forest, matter level (XJ1) | - | 8.15 / 19.04 FAIL (PH) | 2.87 PASS / 6.37 FAIL (PH) | 61881e27d4 | [Forest_matter_k] |
| Weak-lensing amplitude row 25 (WLJ2) | FAILS | FAILS | FAILS; the CMB-fitted reference itself is 5.41 KiDS widths off | WLJ2 | [Row25_WL_amp] PH, control fails |
| Matter power row 24 (WLJ2) | HOLDS | HOLDS | HOLDS / NO VERDICT | WLJ2 | [Row24_power] PH |
| KiDS early-type outer/inner ratio (RGK1, ROF1) | - | - | layout 0.139 vs 0.487 +- 0.071, +4.92; smooth roll-off best 0.145 / 0.141 (NO SMOOTH KEY) | RGK1; 14290ca04a | [KiDS_early_ratio] NP |
| Charge-conserving junction (BJ1) | FAILS THE FOREST | FAILS | FAILS | BJ1 | [BJ1_forest] PH |

## Rule 5's hot share f_hot (R4) and v* multiplier m_v (R3)

| combination | numbers | commit | gate |
|---|---|---|---|
| X-COP retained fraction at the last radius against the counted-once share (RB1; blind RB1R consistent) | 1.095 [0.885, 1.259] | 41eb929f95 (row 15) | [RB1_xcop_share] |
| Outer cluster shear (row 20) | FAIL, about 3 sigma with systematics; not moved by any axis here | 41eb929f95 | standing fail, listed |
| m_v | row 5: 2 v* restores z ~ 2 disc coverage and breaks the forest (scorecard note, not a graded lane) | 41eb929f95 | none: **m_v UNTOUCHED** |

## Fixed-point combinations (no free axis in v3s)

| combination | numbers | commit | gate |
|---|---|---|---|
| GW170817 tensor speed | |Delta v / c| <= 5.1e-32 / 6.2e-32 at 100 Hz | ee4210e959 | [GW170817_cT] |
| PPN gamma, beta; preferred frame | |gamma - 1| <= 9.9e-12 (proxy); alpha1 = alpha2 = 0 at PPN order | 8c5703da06; 11f2dceb59 | [PPN_gamma_alpha] |
| Growth f sigma8 (DESI DR1), PR4 CMB lensing | PASS / PASS at the pinned amplitude | de7a30a041 | [Growth_CMBlens] |
| Blend power n, scale b | QX19 C3: Cassini moves <= 2.0e-5 of its margin; no data distinguishes n or b | - | none: **n, b UNTOUCHED** |

## Standing fails no axis here moves (listed beside the scan, not gates)

Row 20 outer cluster shear (FAIL, about 3 sigma); row 36 DF2, DF4, NGC 147, IC 1613 (FAILS; RGD1: unchanged under rule
6); row 25 weak-lensing amplitude (fails, but its reference fails too).

## Combinations with no lane in the record (candidate sub-lanes)

1. **Same-object slip:** lensing mass and dynamical mass on the same isolated lenses (eta directly), or E_G. Would bite on
   eta, the one action-level prediction (eta = 1 to 6.5e-5) the data barely test.
2. **ISW** (galaxy cross-correlation) for form B as its own row.
3. **GW dispersion / damping** (d_L^GW vs d_L^EM); only c_T at 100 Hz is on the record. v3s has no axis it would move.
4. **Gaia DR4 light deflection gamma, microlensing, epoch astrometry:** none; DR4LIT1 finds no DR4 deflection product.
5. **Q2 as a function of L* below 24 pc and above 90 pc** (a computation, not data): would close or open the L* axis
   between the outer globulars and the wide binaries.
6. **A powered a0(z) sample** (AT2: none on disk can decide): the only route to s.
7. **The relativistic moving-front solution** (JCL1 7.3): not a combination; nothing to scan until it exists.

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
