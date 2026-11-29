# HIW1 FROZEN CRITERIA: red team of the data-side conversion HI line width -> circular speed behind UDP1's gas-rich UDG low

2026-11-19. TEST lane (red team, owner rule: red-team the data team's assumptions behind every failing row). Adopts
nothing, relabels nothing, touches no scorecard. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a
gravitating field component, never a particle. Footings canonical / alt, never pooled. Not blind: UDP1's numbers
(HUD class -0.698, FRIDA -0.376, AGC 114905 -0.727) are known. Frozen before any corrected residual is computed.

## Rows

- H: UDP1's 105 ALFALFA HUDs (Leisman+2017, not FRIDA). F: UDP1's 9 FRIDA rows (FRIDA I i_HI, Leisman W50).
- Prediction side UNCHANGED from UDP1 (copied code path: point mass M* (M/L_r 0.77) + 1.33 M_HI at R = 3 r_h for H;
  FRD1-scaled local law at R_last for F). Residual Delta = log10(g_obs / g_pred) = 2 log10(V_c / V_pred(R)).
- Laws: form B canonical (word), form B alt (reported), Newton (g_N), constant-a0 MOND (a0 = 1.2e-10 m/s^2, the same
  simple nu as UDP1's gl, no EFE). Only V_c (data side) and the mass inputs of step 5 change.

## The conversion chain (each step: central, bracket ends)

V_c = [W50_rot / (2 sin i)] x C_shape x C_ADC, solved jointly by a forward model of the HI profile (route M):
1. Inclination.
   H central = statistical model: random orientations of an oblate disc of intrinsic axis ratio q0, apparent
   q_obs^2 = cos^2 i (1 - q0^2) + q0^2; selection weight w(i) = W50_model(i)^(-3/4) (ALFALFA flux limit
   S_lim ~ W50^(1/2) below 200 km/s, Haynes+2011, volume ~ S_lim^(-3/2)) x q_obs^beta (low-surface-brightness cut:
   the projected surface brightness brightens as 1/q_obs). beta is calibrated so the model's fraction of q_obs > 0.7
   matches the fraction measured for the same 105 HUDs in Durbala+2020's SDSS r-band b/a (on disk); beta >= 0.
   Per galaxy, V_c is set so its W50 equals the model's selection-weighted median W50 (same i-distribution for all;
   the population median is what is graded). q0 central 0.35, bracket 0.2 / 0.5.
   H bracket ends: (a) UDP1's i = 60 deg (sin i 0.866); (b) per-galaxy i from Durbala b/a with q0 = 0.35
   (cos i clipped so i >= 20 deg; b/a missing -> row dropped from (b)); (c) beta = 0 (orientation selection only
   through the ALFALFA weight).
   F central: FRIDA I i_HI; bracket i -+ 1 sigma_i (reported: i - 2 sigma_i, Lelli 2024's lopsidedness point).
2. Rotation-curve shape (W50 traces V where the HI is, not V_flat): V_c(R) = V_f (1 - exp(-R / R_t)), HI surface
   density = the median of FRIDA's published Sigma_HI(R) profiles in units of R_50,HI (FRD1 inputs, on disk);
   R_t / R_50,HI central 0.5, bracket 0.25 (flat early) / 1.0 (still rising at the HI edge).
3. Turbulent broadening: isotropic Gaussian sigma_HI, central 8 km/s, bracket 6 / 10 km/s, included in the model
   spectrum (no separate linear subtraction). W50 is measured on the noiseless model at 50 % of the peak on each side
   (ALFALFA convention; Leisman W50 is already corrected for channel broadening, so no instrumental term).
4. Asymmetric drift: V_rot^2 = V_c^2 - sigma^2 (-dln Sigma_HI / dln R) (sigma constant), floor 0; central ON,
   bracket OFF.
5. Distance and mass: flow-model distances scaled by 70 / H0 with H0 bracket 67 / 74 (M ~ D^2, R ~ D, V_c fixed);
   HI flux scale x 1.0, bracket 0.9 / 1.1; helium 1.33, bracket 1.36; M/L_r 0.77, bracket 0.385 / 1.54.
   (F rows: FRD1's masses; only the HI scale and M/L act, through UDP1's mass factor.)

Route E (empirical cross-check, reported, not in the word): K = V_c,resolved / [W50 / (2 sin i_resolved)] for
dwarfs with resolved HI kinematics and ALFALFA W50 (a100, Haynes+2018, on disk) matched by position (< 1 arcmin) and
velocity (< 100 km/s): McQuinn+2022 Table 2 (V_cor, i) and SPARC (V_flat, i, V_flat <= 80 km/s, Q < 3). Median K with
bootstrap 95 % interval. Route M's central K at the same W50 / i is compared; a difference above 15 % is flagged.

Resolved-curve check (reported): for UDGs with resolved curves (AGC 114905 MP2024; AGC 242019 Shi+2021; any of the
Mancera Pina+2019/2020 HUDs present in Leisman's table) route M's V_c at the paper's i is compared with the published
V_flat / V_max; agreement = within 15 %.

## Statistics and words

Class median of Delta_B (canonical) with UDP1's boot_median 95 % interval, for H and for F. Tolerance band 0.10 dex
(UDP1's rotator systematic).
- LOW EXPLAINED BY CONVERSION: on the central chain, the upper end of the 95 % interval is >= -0.10 for H AND for F.
- LOW STANDS: with every bracket element at the end that raises Delta (most favourable corner), the upper end of the
  95 % interval is still < -0.10 for H AND for F.
- NO VERDICT: anything else (including H and F disagreeing).
- FRAGILE: the word changes when any single element (inclination estimator or q0, R_t, sigma, ADC, H0, HI scale,
  helium, M/L; for F, i -+ 1 sigma) is moved alone to a bracket end from the central chain; also reported on alt.

## Checks

KB1: UDP1's HUD class median (-0.698) and FRIDA median (-0.376), canonical, reproduced to 0.005 dex with the chain set
to UDP1's assumptions (i = 60 deg / FRIDA i, V = W50 / 2 sin i). KB2: the forward model with sigma -> 0, flat curve,
ADC off returns W50 = 2 V sin i to 2 %. KB3: MUTATE nu = 1 -> form B equals Newton. KB4: beta calibration reproduces
the target fraction to 0.02.
Single process, memory < 3 GB. No new downloads planned (all inputs on disk); any download in _external_data/hiw1/.
