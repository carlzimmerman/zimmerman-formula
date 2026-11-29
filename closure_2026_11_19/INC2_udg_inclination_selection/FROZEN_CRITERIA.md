# INC2 FROZEN CRITERIA: can an inclination selection bias explain the HI-rich UDG low?

2026-11-19, frozen 14:02 EST before any INC2 residual is computed. TEST lane (red team of HIW1's dismissal of the
low-inclination escape). Adopts nothing, relabels nothing, touches no scorecard. kappa = 1/2 FITTED; not theory
closed. Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt, never pooled.
Not blind: UDP1 (HUD -0.698, FRIDA -0.376) and HIW1 (central HUD -0.647 [-0.732, -0.517]) are known.

## Geometry (stated once)

V_rot = W_rot / (2 sin i), g_obs = V^2 / R, so the residual Delta = log10(g_obs / g_pred) moves by -2 log10 sin i
(the BTFR mass V^4 moves by -4 log10 sin i). From UDP1's i = 60 deg, zeroing -0.65 needs sin i ~ 0.41 (i ~ 24 deg).
The turbulent floor makes the width-to-V map non-linear at low i; HIW1's forward model (imported unchanged:
w50_units, tables, R_t 0.5 R50, sigma 8, ADC on, H0 70, HI x1, He 1.33, M/L 0.77) handles it.

## Rows and law side

Unchanged from HIW1 / UDP1 (imported from hiw1.py): 105 HUDs (point mass at 3 r_h), 9 FRIDA rows (FRD1-scaled law).
Laws: form B canonical (word), form B alt, Newton, constant-a0 MOND (1.2e-10, same nu). Only the inclination
distribution feeding the data-side V_c changes.

## Forward selection model (part 1)

Shapes (stellar body; the HI disc's rotation axis = the short axis C): triaxial ellipsoids, B/A ~ N(mu_B, s_B),
C/A ~ N(mu_C, s_C), clipped to 0.05 <= C/A <= B/A <= 1. Families:
- T35 (central, oblate-triaxial field disc): B/A 0.90 +- 0.05, C/A 0.35 +- 0.08.
- O20 (thin oblate): B/A 1, C/A 0.20 +- 0.05.   O50 (thick oblate): B/A 1, C/A 0.50 +- 0.08.
- R45 (Rong+2020 cluster UDG, oblate-triaxial): B/A 0.85 +- 0.07, C/A 0.45 +- 0.10.
- P (Burkert 2017 prolate, reported only): B/A = C/A 0.55 +- 0.10 (rotation axis taken as C).
Random orientations (isotropic), 4e5 draws. For each: projected axis ratio b/a (exact ellipsoid projection),
projected area factor S = a'b' / (A B) (transparent body: mean surface brightness inside the circularised r_e scales
as 1 / (a'b'), circularised r_e as sqrt(a'b')), and i = angle between the line of sight and C.

Selection weight: w = S^beta x [W50_model(i)]^(-3/4) (ALFALFA flux limit, as HIW1).
beta (both HUDS-B cuts, <mu_r>_e >= 24 and r_e,circ >= 1.5 kpc, scale the same way with S):
- beta_SB = 2.5 k, k = -d log10 N / d<mu_r>_e of the 105 HUDs above the cut, <mu_r>_e = mug0 - (g-r) + 1.12
  (exponential), fit by maximum likelihood to an exponential tail on [24, 26.5]. This is an UPPER bound on the
  face-on weight (SDSS detection loss at the faint end steepens k and favours inclined objects). CENTRAL.
- beta_r = k_r / 2, k_r = -d log10 N / d log10 r_e of the HUDs above 1.5 kpc (ML power-law tail). Bracket.
- beta_FRIDA: the beta that, for O20-like q0 = 0.25 oblate discs with the SB weight alone, gives FRIDA I's own forward
  model median of 48 deg (SB cut alone). Bracket (lower).
- beta = 0 (HIW1). Bracket.

Inclination per HUD: CENTRAL = posterior of i given its Durbala SDSS b/a with Gaussian measurement noise
sigma_ba = 0.15 (Hu+2023: 58 % change by > 0.1 on re-measurement); no b/a -> the selected population. Bracket:
sigma_ba 0.08 / 0.25; population only (b/a ignored). V_c solved so that the posterior-weighted median model W50
equals Leisman's W50 (HIW1's solve with weights replaced), then V at 3 r_h as in HIW1.

## Words (form B canonical, HUD class median and UDP1 boot_median 95 % interval; tolerance 0.10 dex)

- INCLINATION BIAS EXPLAINS THE LOW: central upper 95 % end >= -0.10.
- PARTLY: not EXPLAINS; most favourable corner (largest of the measured betas, the shape family and b/a treatment
  that raise Delta most) upper end < -0.10; and the central median sits >= 0.10 dex above HIW1's central (-0.647).
- CANNOT: as PARTLY, but the central shift is < 0.10 dex.
- NO VERDICT: central upper < -0.10 but the favourable corner reaches >= -0.10.
- FRAGILE: the word changes when one element alone (shape family, beta source, sigma_ba, b/a vs population, ALFALFA
  weight off) moves to a bracket end. Alt footing reported.
Required beta: the beta (central shapes) at which the HUD median reaches 0 and -0.10; its selected median i and its
predicted fraction of b/a > 0.7 (noise-free and with sigma_ba) are compared with Durbala (0.343) and Hu+2023 (0.56).

## Empirical tests (part 2, reported; can REJECT the required-beta population)

E1: slope of the fixed-i (UDP1 i 60) form B residual against Durbala b/a (OLS, bootstrap 95 %). Prediction under
"law true, every Delta is inclination, i from the required-beta model, b/a with sigma_ba": the MC slope distribution.
Rejected if the observed slope lies outside the central 99 % of the MC.
E2: robust scatter (1.4826 MAD) of the fixed-i residual against the MC prediction under the same hypothesis
(width errors added). Rejected if outside the central 99 %.
E3: the same slope with per-galaxy b/a inclinations (Durbala estimator, q0 0.35): the law predicts zero; reported.
FRIDA: Spearman of residual (FRIDA i_HI) vs i_HI, and i_HI vs Durbala b/a-based i (q0 0.35); n = 9, reported.

## Independent inclinations (part 3, reported)

AGC 114905: residual at i = 32 (Mancera Pina+2022, HI), 31 (Mancera Pina+2024, deep optical), 15 (Lelli 2024 fit),
10.8 (the MOND-required value quoted by Mancera Pina+2022), using UDP1's resolved-row recipe scaled by
(sin i_UDP1 / sin i)^2. FRIDA I statement that GTC optical inclinations agree for about half the sample (no numbers
yet) recorded as such. Literature numbers from arXiv source (FRIDA I 2611.14635, Leisman 1703.05293, Rong 1907.10079)
or web summaries (PROVISIONAL).

Checks: KC1 HIW1 central reproduced (-0.647) with beta 0, oblate q0 0.35, population i. KC2 MC: oblate thin random
orientation gives median i 60 deg and uniform cos i. KC3 MUTATE nu = 1: form B = Newton on HUD rows.
Single process, memory < 4 GB. Downloads in _external_data/inc2/.
