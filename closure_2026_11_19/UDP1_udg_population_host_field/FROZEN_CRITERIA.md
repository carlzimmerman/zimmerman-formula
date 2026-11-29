# UDP1 FROZEN CRITERIA: is the "low" of row 36 a property of a few objects or of the low-surface-brightness population, and does it track the host field?

2026-11-19. Written and frozen before any UDP1 residual is computed. TEST lane. Adopts nothing, relabels no lane,
changes no scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component,
never a particle. Footings canonical (a0 9.3603e-11) / alt (1.1312e-10), never pooled.

## What I saw before freezing (not blind)

- RB2 / RB2R / row 36: DF2 -0.743 / -0.781, DF4 -0.943 / -0.981, NGC 147 -0.554 / -0.585, IC 1613 -0.537 / -0.574 dex
  in g below form B. RB2 class medians: MW ultra-faints +0.63 (HIGH), bright M31 +0.27 (HIGH), Coma UDGs +0.33,
  MW classical +0.28, LG field +0.05 (canonical). So the record already shows hosted classes sitting ABOVE form B.
- FRD1: ALFALFA W50 / (2 sin i) of 10 FRIDA UDGs is 0.34 to 0.86 x form B's V_flat (median about 0.64).
- UD1: AGC 114905's outer V is 26.9 km/s against 62.2 (law, canonical).
- The Gannon et al. living UDG catalogue (downloaded today) values were read (names, sigma, masses), not graded.
No UDP1 residual, correlation or class median had been computed when this file was written.

## Sample (one row per object; precedence: resolved rotation > plateau rotation > stellar dispersion > GC dispersion)

Dispersion systems (Wolf estimator at r_1/2 = (4/3) R_e, Plummer, isotropic; the RB2 / U1 build, copied):
- D1 MW satellites, D2 M31 satellites, D3 Local Group / Local Volume field: the Local Volume Database files on disk
  (`real_research/data/dsph/lvd_*.csv`), RB2's loader and selection (LMC, SMC, M 32 excluded; Sagittarius excluded as
  disrupting), stellar masses as in RB2 (Upsilon_V = 2), RB2's default binary factors (Arroyo-Polonio 2026, "free").
- D4 group UDGs: DF2, DF4 (U1 / RB2 inputs, 20 Mpc), NGC 5846_UDG1, UDG1137+16 (Gannon+2024 catalogue).
- D5 cluster UDGs, stellar dispersion: Coma (Freundlich+2022 table on disk, 11 rows; plus Yagi358 from Gannon),
  Perseus (PUDG R15, R16, R84, S74), Hydra I (UDG 1, 4, 7, 9, 11, 12), Virgo (VCC 1287) from Gannon+2024.
- D6 cluster UDGs, GC dispersion only (Virgo NGVS: VCC 1017, VCC 1052, VCC 615, VCC 811, VLSB-B, VLSB-D, NGVSUDG-19,
  NGVSUDG-20): same estimator; flagged (GC tracer radius is not r_1/2).
- D7 field UDG with stellar dispersion: DGSAT-I.
Gannon rows for objects already present elsewhere (Antlia II, And XIX, Sagittarius, WLM, DF44, DFX1, Yagi275,
J130026, DF2) use the other source. Circularised R_e = R_e,maj sqrt(b/a) where b/a is given; else R_e as given.

Rotators (dex in g = 2 log10(V_obs / V_pred) at the evaluation radius):
- R1 FRIDA gas-rich UDGs (FRD1's law V_flat and Newton V_flat; observed W50 / (2 sin i_HI), Leisman+2017 W50, FRIDA i).
- R2 other ALFALFA HI-bearing UDGs (Leisman+2017, on disk): V_obs = W50 / (2 x 0.866) (median sin i of random
  orientations), inclination scatter 0.27 dex in g added to s_i; M* from M_g, g-r with FRD1's recipe (M/L_r 0.77),
  M_b = M* + 1.33 M_HI; V_pred: the law of a point mass M_b at R_out = 3 r_h (deep regime: about (G M_b a0)^(1/4)).
- R3 AGC 114905 resolved (UD1: outer ring R 9.9 kpc, V 26.9, V_bar 21.4).
- R4 McQuinn+2022 plateau rotators not in SPARC (point mass M_bary at R_max). Rising curves are not used.
- R5 SPARC control: every galaxy with Q < 3 and i >= 30 deg; residual = mean over the outermost 3 points of
  log10(g_obs / g_pred), g_N from the rotmod components, Upsilon_disk 0.5, Upsilon_bulge 0.7.

## Predictions (three models, both footings)

- Form B: the isolated law g = nu(g_N / a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), no external field; for dispersion
  systems with a host, RB2's tidal cut at the Jacobi radius (k = 3, g_iso(r_J)/r_J = 3 g_ext / d), copied.
- Newton: g = g_N.
- MOND + EFE reference: the record's 1D angle-averaged external-field law (FRD1 / EFC1 copy) with the owner's
  actual-field reading: e_N from nu(e_N) e_N = g_ext / a0. Labelled "QUMOND+EFE (1D angle average)"; it is the
  standard reference, not form B.

## External field g_ext (frozen recipe: host mass / distance^2)

g_ext = V_host^2 / d (isothermal host, M(<d) = V_host^2 d / G), with d floored at 50 kpc; beyond r_200 = V_host / (10 H0)
(H0 = 70) the host is a point mass V_host^2 r_200 / d^2. Coma uses the record's hydrostatic beta model (RB2 / S1 copy).
Hosts (V_host km/s; bracket +-20 %): MW 200, M31 230 (RB2 / SE2); NGC 1052 200 (NH2 GC mass 3.9e11 inside 40 kpc);
NGC 5846 group sqrt(2) x 320; UGC 6594 group 150; Perseus sqrt(2) x 1280; Hydra I 735 (Iodice+2020: 2e14 Msun inside
1.6 Mpc); Virgo / M87 700.
Distance: Local Group objects use the 3D distances in the LVD (distance_host / distance_m31; LG field: quadrature sum
of the MW and M31 fields). Others: projected distance from the host centre on the sky (coordinates from the papers /
CDS Sesame), central d = (4/pi) d_proj, bracket [d_proj, 2 d_proj]. UDG1137+16 has no position: d = 150 kpc, bracket
[50, 400]. Every row also gets the field floor in quadrature: 0.01 a0, bracket [0.003, 0.05] a0. Field systems
(R1, R2, R3, R4, R5, D7, Local Volume field beyond 1.5 Mpc of both MW and M31) carry the floor only.

## Errors

s_i (dex in g) = sqrt(s_meas^2 + 0.15^2) for dispersion rows (s_meas = 2 e_sigma / (sigma ln10), the side toward the
prediction); rotators: s_meas from e_V (or e_W50) the same way, + 0.10 systematic (+ 0.27 inclination for R2).
A row is LOW if Delta + 2 s_i < 0 and HIGH if Delta - 2 s_i > 0.

## Statistics (each footing separately; never pooled)

- S1 whole-sample median of Delta_B with XF1's boot_median 95 % interval (copied); fraction LOW.
- S2 Spearman rho of Delta_B against log10(g_ext / a0), permutation p (10 000, seed fixed); Theil-Sen slope with a
  2 000-resample bootstrap 95 % interval. Run on (a) the full sample and (b) the dispersion-only rows (one estimator).
- S3 the same against log10 Sigma_* (M* / (2 pi R_e^2), Msun / pc^2) and against log10(g_ext / g_N,int) (reported).
- S4 class medians (N >= 5): CLASS LOW / CLASS HIGH / CLASS CONSISTENT by the 95 % interval.
- S5 environment bins: field (floor only), satellite / group (D1, D2, D4, LG field inside 1.5 Mpc), cluster (D5, D6).
- S6 the same S1, S2, S4 for Newton and for QUMOND+EFE; chi^2 / N with s_i for each model.

## Words (per footing)

W1, extent of the low:
- LOW IS UNIVERSAL: S1 median < 0 with its interval below 0, AND the median Delta_B < 0 in each of the three
  environment bins of S5 (bins with N >= 5).
- LOW IS ISOLATED TO FEW OBJECTS: LOW rows <= 10 % of the sample AND the S1 interval does not lie below 0.
- otherwise NO VERDICT (W1), with the S4 class statements quoted.

W2, host field:
- LOW TRACKS HOST FIELD: S2(a) rho < 0 with p < 0.01, AND S2(b) rho < 0 with p < 0.05, AND the full-sample Theil-Sen
  interval lies below 0.
- HIGH TRACKS HOST FIELD (the opposite sign; added here so a positive trend is not filed as no verdict): the same with
  rho > 0 and the interval above 0.
- NO HOST-FIELD TRACK: p >= 0.05 on both S2(a) and S2(b).
- otherwise NO VERDICT (W2).

Which pattern the data want (reported, not a word on form B): the model with the smallest chi^2 / N; and whether
QUMOND+EFE's residuals still track g_ext (S2 on its residuals).

## FRAGILE rule

A word is FRAGILE if it changes under any single one of: the other footing; all distances at d_proj or at 2 d_proj;
V_host at -20 % or +20 %; the floor at 0.003 or 0.05 a0; all stellar masses x2 or /2; dropping any one class (jackknife
by class); the D6 GC-dispersion rows dropped.

## What it means for row 36 (stated in advance)

- If W1 = LOW IS ISOLATED TO FEW OBJECTS: row 36 is a few-object fail; form B's population fit is not the issue.
- If W1 = LOW IS UNIVERSAL: row 36 is a symptom of a population-wide over-prediction; a0 or the kernel, not hosts.
- If W2 = LOW TRACKS HOST FIELD and QUMOND+EFE removes the trend: the data want an external-field effect; the no-EFE
  choice is what fails.
- If W2 = HIGH TRACKS HOST FIELD or NO HOST-FIELD TRACK: the low rows are not an external-field signature, and adding
  an EFE would make hosted rows worse.
None of these changes row 36's FAILS.

## Checks

KA1: RB2's DF2 / DF4 form-B residuals reproduced (-0.743 / -0.943 canonical) to 0.005 dex. KA2: FRD1's V_flat law for
the FRIDA rows: my point-mass at R_last within 10 % of FRD1's (reported, the FRD1 values are used). KA3: UD1's 62.2 km/s
outer law speed for AGC 114905 within 1 %. KA4: deep limit V^4 = G M a0 by hand in SI. KA5: EFE function -> isolated law
at g_ext -> 0 and -> Newton x nu(e_N) for g_N << e_N. MUTATE: kernel nu = 1 must turn form B into Newton exactly;
shuffled g_ext must kill any S2 correlation (|rho| < 0.15 median over 200 shuffles).
