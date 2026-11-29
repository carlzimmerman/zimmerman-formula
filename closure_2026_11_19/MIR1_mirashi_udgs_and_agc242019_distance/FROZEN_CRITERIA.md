# MIR1 FROZEN CRITERIA (written 2026-11-19 14:07 EST, before any law prediction against the Mirashi speeds and before any AGC 242019 fit)

TEST lane, not blind (the UDL1 census quotes rough point-mass offsets for the Mirashi six; those are NOT used and are not
graded numbers). Adopts nothing, relabels nothing, no scorecard change. kappa = 1/2 FITTED; not theory closed. Cold dark
energy is a gravitating field component, never a particle. Footings never pooled.

Law (copied, not imported, from FRD1 / U320 / UDP1): g = nu(g_N / a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), a0 canonical
9.360324825027975e-11, alt 1.1312035414413022e-10 m/s^2; external field by EFC1's angle average with the owner's 11-12
actual-field reading (nu(e_N) e_N = e_act); disc forces by FRD1's thick-disc ring code (exponential vertical, h = 0.3 kpc).
Twins: Newton (baryons only); MOND constant a0 = 1.2e-10 with the same kernel and the same external-field treatment.
Known-answer gates (must pass or no grade): ring code vs Freeman thin disc (1 %); glaw by hand in SI (1e-12); actual-field
inversion round trip (1e-9); deep limit v^4 = G M a0 (3 %); MUTATE nu = 1 gives Newton to 1e-12.

## PART A: Mirashi et al. 2026 (arXiv 2605.17253), six Guo-2020 candidates

Inputs read from the arXiv source (main.tex, tables tab:sample_table, tab:bary_masses_corrected, tab:corrected_radii,
tab:vel_corrections): D, ALFALFA S_int, M*, uGMRT M_HI, r_HI (+- error), HI-ellipse b/a, channel-map full width W (+- error),
W20 (own spectra).

A1 Baryons. M_gas = 1.33 M_HI. Central M_HI = uGMRT (the paper's). Bracket high end = ALFALFA (2.356e5 D^2 S_int; the
interferometer may resolve out diffuse flux; the paper says single-dish baselines are high). M* = the paper's (Guo 2020,
Bell03 Kroupa) x {0.5, 1, 2} (frozen M/L bracket). No molecular gas (reported +10 % gas variant only).

A2 Geometry. Gas: the median FRIDA I Sigma_HI(R / R_HI) shape (FRD1's 12 profiles, each in units of its own R_HI at
1 Msun/pc^2, median, normalised to unit mass), scaled to the galaxy's r_HI and normalised to its M_gas. Stars: exponential
disc, R_d = r_HI / 5. Both through FRD1's ring code. Geometry bracket element: point mass (UDP1 HUD style, all baryons
inside r_HI) as the other end. Stellar R_d = r_HI / 3 and / 10 reported only.

A3 Radius. r_HI as measured (resolved, the paper's major-axis value at 1 Msun/pc^2; NOT a mass-size estimate; flag: no
row uses Wang 2016 mass-size). Random bracket: r_HI +- its quoted error. Beam element: published vs deconvolved with a
beam HWHM of 20 arcsec (the paper's 30-50 arcsec FWHM): a' = sqrt(a^2 - h^2), b' = sqrt((q a)^2 - h^2), q' = b'/a'.
The deconvolution changes r_HI and b/a together.

A4 Speed definition. The published V is half the end-to-end channel-map width (3-sigma emission), not a rotation speed.
Frozen correction to a projected rotation width, Tully-Fouque in the low-width limit: W_R^2 = W^2 - W_t^2. Then the
circular speed V_c^2 = (W_R / (2 sin i))^2 + eta sigma^2 (asymmetric drift at the HI edge), sigma = 8 km/s.
  S_lo: W_t = 38 km/s (TF's W20 value), eta = 0.
  S_c (central): W_t = 20 km/s (edge at 1.25 sigma, sigma 8), eta = 2.
  S_hi: W_t = 0 (as published), eta = 3.
  Reported only: "as published" (W_t = 0, eta = 0) and the W20 route (W = own W20, W_t = 20, eta = 2).
  If W^2 - W_t^2 <= 0 the row is NOT EVALUABLE at that corner.

A5 Inclination. sin i = sqrt((1 - q^2) / (1 - q0^2)), q = HI-ellipse b/a; q0 in {0.2, 0.4, 0.6} (central 0.4). If q <= q0,
sin i = 1 (i = 90; flagged; AGC 191707 at q0 = 0.6). Random: b/a +- 0.05. Grading gate: i(q0 = 0.2, central b/a) >= 30 deg;
below it the row is reported, not graded (UGC 9500, b/a 0.98, is expected to fall here).

A6 Distance. Hubble-flow distances (ALFALFA). Random: sigma_D = sqrt((sigma_v / 70)^2 + (0.05 D)^2) with sigma_v = 200
km/s; 400 km/s for the Virgo-region pair UGC 7983 and AGC 220901. Scaling with D = f D0: M ∝ f^2, r ∝ f, V fixed.

A7 External field. e_act bracket {0, 0.01, 0.05} a0 (FRD1). Per-object host value added to the bracket from the paper's
dist_gr / R_vir,gr = x: e_host = V_h 10 H0 / x^2 (x >= 1) or V_h 10 H0 / x (x < 1), V_h = 300 km/s (groups), 700 km/s
(Virgo, for AGC 220901), in a0 of the footing. Environment flags (reported, graded anyway): UGC 7983 (tidal,
x = 1.9), AGC 220901 (x = 0.38, inside Virgo).

A8 Statistic. Delta = log10(V_obs / V_pred) at r_HI, per galaxy and per footing; V_pred = sqrt(g_law(r_HI) r_HI).
Corners. Systematic elements (common to all galaxies): M/L {0.5, 1, 2}, HI mass {uGMRT, ALFALFA}, geometry {disc,
point}, speed {S_lo, S_c, S_hi}, q0 {0.2, 0.4, 0.6}, beam {published, deconvolved}, e_act {0, 0.01, 0.05, e_host}.
Random elements (per galaxy, independent): D, r_HI, b/a, W (each +- 1 sigma, added in quadrature as dex).
Per-galaxy envelope: [min, max] over systematic corners of (Delta -+ 2 sigma_rand).
Per-galaxy word: STILL FAILS LOW if the envelope max < -0.05 dex; PASSES if |Delta_central| <= 0.05 and the envelope
contains 0; otherwise NO VERDICT (subclass HIGH if the envelope min > +0.05). NOT EVALUABLE corners are dropped and the
count reported; if the central corner is not evaluable the word is NO VERDICT.
Pooled (graded galaxies): at each systematic corner the mean Delta over galaxies, random sigma = rms(sigma_rand) / sqrt(n);
same words on the pooled envelope [min, max] over corners of (mean -+ 2 sigma). Also reported: the authors' four
(UGC 6438, UGC 7983, AGC 191707, AGC 733302) as a subset, ungraded.
Both footings must give the same word; else NO VERDICT (FOOTING).
FRAGILE: the "central reading" is the word from the central corner alone with +- 2 sigma_rand. The central reading is FRAGILE
if moving any single systematic element to either end of its bracket (others central) changes it. The graded word is the
envelope word; the central reading and the FRAGILE flag are reported beside it.
Newton and MOND (a0 = 1.2e-10) twins: same corners and words, reported.

## PART B: AGC 242019 sealed distance (Shi+2021 arXiv 2101.01282; Gault+2021)

Inputs read from the arXiv source of Shi+2021 (ms.tex, table tab_ring_result): HI rings R = 0.67-8.75 kpc, V_circ_obs
(asymmetric-drift corrected; V_rot reported), V_gas (He x 1.36, sech^2 h 0.1 kpc, rescaled to x 1.33 / 1.36), V_star at
Upsilon_3.6 = 0.6 (rescaled by Upsilon / 0.6), all at D0 = 30.8 Mpc, i per ring ~70-73. Halpha points reported only.

B1 Distance scaling. At D = f D0: R -> f R, V_bar^2 -> f V_bar^2 at the same angular ring (so g_N per ring is unchanged), V_obs
unchanged. Predicted V^2 = g_law(g_N) f R.
B2 Fit. chi^2 over the 7 HI rings, sigma = quoted error (+) the inclination term V cot(i) (3 deg), D on a grid 3-50 Mpc
(step 0.01). Corners: Upsilon_3.6 {0.2, 0.5, 0.8} (U320's bracket; Shi's 0.6 reported), e_act {0, 0.01, 0.05}, i offset
{-3, 0, +3} deg. D_formB(footing) = best-fit D at central (0.5, 0.01, 0); sealed window [D_lo, D_hi] = min / max over
corners of the Delta chi^2 = 1 interval ends. chi^2_min / dof reported (shape test: if chi^2_min / dof > 3 at central, the
seal is stated as "best fit, poor shape").
Known answer (gate, provisional source): MOND twin a0 = 1.2e-10 must land within 12.5 +- 2.0 Mpc (Lelli 2024 12.5 +- 0.6;
different Upsilon / inclination priors).
B3 Probability. p(D) ∝ D^2 exp(-(V_f - H0 D)^2 / (2 sigma_v^2)), D in 1-80 Mpc. V_f: Shi's Mould-corrected 2237 km/s
(central), Local-Group frame and CMB frame from the heliocentric 1840.4 (reported). H0 {70 central, 73}. sigma_v {150,
250 central, 400}. Plus Lelli's Gaussian 30.8 +- 7.7 (reported). P_window = P(D_lo <= D <= D_hi) per footing; headline at
the central model; range over the reported models. (CosmicFlows-4 calculator now needs an account: not used.)
B4 Grading rule for a future TRGB / SBF / Cepheid distance D_T +- sigma_T (stat (+) sys; not BTFR, not flow):
  PASSES if D_lo - sigma_T <= D_T <= D_hi + sigma_T; FAILS if D_T > D_hi + 2 sigma_T or D_T < D_lo - 2 sigma_T; else
  NO VERDICT. Per footing; both must agree, else NO VERDICT (FOOTING). Reported beside: the form B curve residual
  median log10(V_obs / V_pred) over the 7 rings at D_T, central corner.
PREDICTION_AGC242019.md is written from the run output and its SHA-256 recorded in SEAL.md before this lane ends.
