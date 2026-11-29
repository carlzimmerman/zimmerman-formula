# LGJ1 frozen criteria: full-profile Jeans modelling of NGC 147 and IC 1613 (row 36), with NGC 185 and Fornax as controls

2026-11-19, 15:10 EST. Written before any LGJ1 script exists and before any model is computed against data. The author has
read the published tables listed below (Geha et al. 2010 Tables 1, 3, 4, 5; Crnojevic et al. 2014 Tables 1, 2; Taibi et al.
2024 MUSE Tables 1, 3, 4 and the observing log; Oh et al. 2015 VizieR galaxies and rotdmbar) and RB36's RESULT.md / rb36.out,
so the lane is not blind. TEST lane: adopts nothing, relabels no lane, changes no scorecard word. kappa = 1/2 FITTED; not
theory closed. Cold dark energy is a gravitating field component, never a particle. Footings canonical (a0 9.3603e-11 m/s^2)
and alt (1.1312e-10), graded separately, never pooled. Form B: no external field. No git actions.

## 0. Why

RB2 / RB36 graded NGC 147 and IC 1613 with one Wolf-type mass at r_1/2 (rotation folded in through sigma^2 + K v^2).
RB36: NGC 147 -0.164 / -0.196 (NO LONGER LOW, FRAGILE / LOW, FRAGILE); IC 1613 -0.389 / -0.433 (LOW, FRAGILE). LGJ1
replaces the single radius with the published PROFILES: a spherical Jeans model with constant anisotropy, in which mass
follows the measured light (plus measured gas), predicting the line-of-sight second moment V_rms(R) = sqrt(V^2 + sigma^2)
at every published bin, under form B, Newton and constant-a0 MOND. The same machinery is applied to two controls that
RB36 places above the law (NGC 185 +0.091 / +0.064; Fornax +0.063 / +0.025) so the method is not one-sided.

## 1. Gravity (spherical, algebraic)

- Newton: g = g_N(r) = G M(<r) / r^2.
- Form B: g = g_N nu(g_N / a0), nu(y) = 1/2 + sqrt(1/4 + 1/y), a0 per footing. Satellites (NGC 147, NGC 185 of M31,
  V_c 230 km/s; Fornax of the MW, V_c 200 km/s) get RB2's tidal cut copied from rb36.py: r_J solves g_iso(r_J) / r_J =
  3 V_c^2 / d^2 with d = LVD distance_host; beyond r_J the phantom part is frozen (g = g_N + (g_iso - g_N)(r_J) r_J^2 / r^2).
  IC 1613 (field): no cut. No external field.
- Constant-a0 MOND twin: same nu, a0 = 1.2e-10, no cut, no external field.

## 2. Jeans model

- Tracer = mass-follows-light stellar profile, spherical, circularised: Sersic profile deprojected with the
  Prugniel-Simien form (p = 1 - 0.6097/n + 0.05463/n^2), normalised numerically to the total L_V.
- Mass: M(<r) = Upsilon_V L_V(<r) + M_gas(<r). Gas: IC 1613 only (others negligible: NGC 185 1.2e5 Msun of HI, disclosed);
  for the stellar Jeans model the gas disc's cylindrical enclosed mass is used as a spherical enclosed mass.
- Constant anisotropy beta. sigma_r^2 nu = r^(-2 beta) int_r^inf nu g s^(2 beta) ds; projected
  sigma_los^2(R) Sigma(R) = 2 int_R^inf (1 - beta R^2 / r^2) nu sigma_r^2 r dr / sqrt(r^2 - R^2).
  The Jeans second moment is the TOTAL second moment (ordered + random), compared with the observed
  V_rms = sqrt(V^2 + sigma^2) per bin (Geha's own k-independent quantity). Error: (V dV, sigma dsigma) in quadrature / V_rms.
- Primary beta = 0. Bracket beta = -0.5 and +0.5.
- Observed radius -> model radius: R = |x| sqrt(1 - eps) (circularised; x = major-axis distance) for both photometry and
  kinematics. Bracket "geometry": R = |x| with the major-axis photometric radius.

## 3. Inputs (frozen)

**NGC 147.** Kinematics: Geha et al. 2010 Table 4, all 17 major-axis bins (V, sigma; x from -14.7' to +14.7').
Photometry primary: Crnojevic et al. 2014 Table 2 composite Sersic (r_eff 6.70' major axis, n 1.69, M_V -16.5 at 712 kpc,
i.e. m_V,0 = 7.76), eps 0.46. Bracket: Geha 2010's own j(R,z) (alpha -0.940, delta -3.982, b 10.72', circularised with
q_a 0.56) at M_V -15.5 for 675 kpc. Distance primary 676 +- 28 kpc; brackets 712 (Crnojevic) and 734.5 (LVD).
Upsilon_V: Weisz 2014 SFH x E-MILES at [M/H] -1.31 (CFG827 / RB36 code, copied), prior 0.15 dex; brackets [M/H] -1.71 and
-0.71; reported (not graded) priors: Geha's Chabrier ceiling 2.26.
Radial-range brackets (tidal flag): (a) |x| <= 10' (drops the four outer bins at 11.1-14.7', where sigma falls and
Crnojevic's profile approaches the region where tails begin); (b) |x| <= 4' (Geha's own M/L fit range).

**IC 1613 (stars).** MUSE (Taibi et al. 2024) main sample per field: F1 v -231.3 +- 0.7, sigma 12.1 (+0.6 -0.5); F2 -236.2 +-
0.7, 9.0 +- 0.6; F3 -234.5 +- 1.3, 8.2 (+1.2 -1.0); systemic -230.9 +- 0.7 (HI-axis linear model); field radii from the
observing-log centres vs the optical centre (01:04:47.8 +02:07:04): 0.36', 2.91', 5.76' (projected; treated as major-axis
distance x). V = v_F - v_sys (not de-projected). Kirby 2014's 10.8 (+1.0 -0.9) is reported, not used in chi^2.
Photometry: exponential (n = 1), LVD r_h 7.57' major axis, eps 0.2, M_V -15.12 at the LVD distance 731 kpc. Bracket: r_h from
Hunter & Elmegreen's R_D 0.58 kpc at 0.7 Mpc (r_eff = 1.678 R_D, rescaled). Distance primary 731; bracket 759 (Bernard 2010).
Upsilon_V SFH (0.657 at -1.31) with the same brackets.
Gas: M_gas = 1.33 M_HI with RB36's LVD-flux mass (8.11e7 at 731 kpc) as primary; brackets Oh 2015's M_gas 5.93e7 at 0.7 Mpc
(rescaled), and the LITTLE THINGS moment-0 map's own flux x 1.33. Radial shape from the LITTLE THINGS natural-weighted
moment-0 map, azimuthally averaged in ellipses (Oh 2015 centre 01:04:49.6 +02:08:14.1, PA 73.7, i 48).
Radial-range brackets: drop F1 (HI hole / young population), drop F3.

**IC 1613 (gas rotation curve).** Oh 2015 VizieR rotdmbar "Data" rows (asymmetric-drift corrected, i 48, D 0.7 Mpc;
R = R x 2.0 kpc, V and e_V x 20.51 km/s), radii rescaled to the adopted distance. Baryons: stellar exponential thin disc
(R_d = r_eff,circ / 1.678) + gas thin disc from the map profile, Newtonian g_N in the plane by direct summation on a polar
grid (softening 0.1 kpc); form B / MOND: g = g_N nu(g_N / a0) (algebraic). Statistic: Delta_gas = log10 of the
inverse-variance weighted mean of V_obs^2 / V_pred^2; its error inflated by sqrt(N / n_eff), n_eff = R_max / beam FWHM.
Brackets: i 39 (Read 2016) and 53.5 (FN4a's cube fit); an extra pressure term from the map's own moment-0 / moment-2
profiles (V_c^2 += -sigma_HI^2 dln(Sigma sigma_HI^2)/dlnR, a double correction, toward the law); R >= 1 kpc only;
the gas-mass and Upsilon brackets as for the stars; distance 759. Reported: the inclination at which Delta_gas = 0.

**Controls.** NGC 185: Geha 2010 Table 5 (14 bins), Crnojevic Sersic (r_eff 2.94', n 1.78, M_V -15.5 at 620 kpc), eps 0.22,
distance primary 616 +- 26 (Geha), bracket LVD 648.6; SFH Upsilon_V; same beta / range ((a) |x| <= 10', (b) |x| <= 4')
brackets. Fornax: Walker et al. 2023 M2FS HiRes catalogue (on disk), my own binning, frozen cuts: target Fornax_1, unique
sources (Gaia id, else ObjID), goodNobs >= 1, e_VlosAvg < 5 km/s, loggAvg < 4.0, no chi2 / carbon flags (any obs),
f_Vlosvar = 0, Gaia PM within 3 combined sigma (+ 0.05 mas/yr) of (0.381, -0.358) mas/yr when PM exists, parallax <
3 e_plx; velocity: iterative 3-sigma clip starting at 55 +- 40 km/s. Elliptical radius (centre 39.9971, -34.4492; PA 42.7;
eps 0.29), circularised; 8 equal-number bins; per bin ML mean and dispersion with the measurement errors; V_rms = sigma
(rotation of Fornax is < 2 km/s and not modelled; disclosed). Photometry: Plummer (Sersic-free) with the LVD r_h (19.9'
major) and M_V -13.39 at 142.6 kpc (distance error 3.2 kpc). Brackets beta, Upsilon Z, range (inner 6 bins).

## 4. Statistics and words

- Per object, footing and law: zero-parameter prediction V_rms,pred(R) at Upsilon_SFH. chi2_fix = sum (O - P)^2 / e^2.
- Level: Delta_J = log10 s, s = the weighted least-squares scale on V_rms^2 (model V^2 x s fits the data V^2, weights
  1 / (2 O e)^2). This is the profile analogue of RB36's Delta (log g_obs - log g_B). Stat error from the fit, x
  sqrt(chi2_red) when chi2_red > 1. Total s_J = sqrt(stat^2 + (k_U 0.15)^2 + (k_D sigma_logD)^2), k_U and k_D the numerical
  derivatives of Delta_J with log Upsilon and log D.
- Shape: chi2 at the best scale, p_shape from chi2 with N - 1 dof.
- Words (form B, each footing):
  - **STILL FAILS LOW**: Delta_J + 2 s_J < 0.
  - **FAILS HIGH**: Delta_J - 2 s_J > 0 (reported for controls; for targets this is reported as FAILS HIGH).
  - **PASSES**: neither, and p_shape >= 0.001.
  - **NO VERDICT**: the level passes but p_shape < 0.001 (the model cannot describe the profile), or 2 s_J > 0.5 dex (no
    power), or a known-answer check fails.
  - **FRAGILE** appended when one single bracket (beta -0.5 / +0.5; [M/H] -1.71 / -0.71; distance brackets; photometry
    bracket; geometry bracket; radial-range brackets; IC 1613 r_h, gas-mass brackets) changes the word. Corners reported,
    not graded.
- IC 1613: the stars give the object's word; the gas rotation curve is graded separately with the same words (shape
  test on the rotation curve with n_eff dof). If the two tracers disagree the object reads "<stars word>; gas <word>
  (tracers disagree)".
- Newton and MOND twins: the same Delta_J, s_J and words are reported for each (not grades of form B).
- One-sidedness: the change Delta_J(LGJ1) - Delta(RB36 primary) is reported for the two targets and the two controls on
  each footing. If the targets rise out of LOW while a control rises into FAILS HIGH, RESULT.md says the method lift is
  not free.

## 5. Known answers (must pass before any word is read)

- KA1 Jeans vs Plummer analytic (Newton, isotropic): sigma_p^2(R) = 3 pi G M / (64 sqrt(R^2 + a^2)), max error < 1 %.
- KA2 deep-MOND virial: a low-mass Plummer in deep MOND, isotropic: mass-weighted projected sigma^4 = (4/81) G M a0,
  within 3 %.
- KA3 deprojection: the Prugniel-Simien nu re-projected matches the Sersic Sigma within 3 % at 0.1-5 r_eff (n 1, 1.69).
- KA4 thin-disc summation vs Freeman's exponential-disc curve: within 3 % at 0.5-5 R_d.
- KA5 Geha 2010 reproduction: Newton, Geha photometry, beta 0, Upsilon fitted on the |x| <= 4' bins: M/L_V within 25 % of
  4.24 (NGC 147) and 4.57 (NGC 185) (their models are axisymmetric two-integral; 25 % allows for the spherical reduction).
- KA6 SFH Upsilon: NGC 147 1.1713, IC 1613 0.6571 (CFG827) to 1e-4.
- KA7 Fornax: my global member dispersion within 15 % of LVD's 12.1.

## 6. Mutation (`--mutate`, separate outputs)

- MU1: the V_rms values shuffled across radii (seeded): p_shape must fall (bites if any object's shape p drops below 0.001
  or its word changes).
- MU2: form B's slot computed with Newton: Delta_J must shift by the Newton-B gap (bites if words change).
- MU3: data V_rms x 1.5: Delta_J must rise by 0.352 (log 2.25) to 1e-3.

## 7. Hand estimate (frozen, before computing)

NGC 147 under form B with Crnojevic light and SFH Upsilon: Delta_J about -0.1 +- 0.1, PASSES, FRAGILE (photometry and range).
IC 1613 stars: about -0.3, STILL FAILS LOW, FRAGILE. IC 1613 gas at i 48: about -0.5, STILL FAILS LOW; i 39 does not
rescue it. Controls: +0.0 to +0.2, PASSES. Newton: NGC 147 near 0 or below; IC 1613 above 0.
