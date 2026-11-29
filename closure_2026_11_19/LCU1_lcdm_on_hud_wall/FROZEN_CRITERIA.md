# LCU1 FROZEN CRITERIA: does LCDM, with its own published ingredients fixed in advance, fit the HI-rich UDGs (HUDs) on the identical chain?

2026-11-19. TEST lane (owner rule: same rules of engagement for both sides; test where LCDM claims strength on raw
data; never assume LCDM is right). Adopts nothing, relabels nothing, touches no scorecard. kappa = 1/2 FITTED; not
theory closed. Cold dark energy is the record's gravitating field component, never a particle; LCDM's component is
called "LCDM's halo" here. Footings canonical / alt never pooled. Not blind: HIW1 (form B HUD -0.647 central), CDT1
(matched SPARC +0.005) and INC2 numbers are known. Frozen before any LCDM prediction is compared with data.

## Rows and the shared chain (read-only reuse)

- HUD: HIW1's 105 rows (Leisman+2017 HUDs, FRIDA objects excluded), executed from hiw1.py up to its main block
  (no edit). Baryons: point mass M* (M/L_r 0.77 x L_r) + 1.33 M_HI at R = 3 r_h, H0 = 70. Data side: HIW1 central
  V_c (hiw1_table.csv column Vc_central). Per-row error s_i = HIW1's h["s"] (W50 error, 0.27 inclination, 0.10 sys).
  Delta = log10(g_obs / g_pred), g_obs = V_c^2 / R.
- SPARC matched dwarfs: UDP1's R5 rows (SPARC Q < 3, i >= 30, last three rotmod points, M/L 0.5 disc / 0.7 bulge,
  gas x 1, M_b = 0.5 L36 + 1.33 M_HI), matched to HUDs with CDT1's rule (|dlog M_b| <= 0.3 and |dlog(R / r_M)| <=
  0.15, r_M = sqrt(G M_b / a0_canonical)). Graded set = the union of SPARC galaxies matched to at least one HUD,
  one row per galaxy (Delta = mean over the three points, as UDP1); s_i = sqrt(median(2/ln10 eV/V)^2 + 0.10^2).
  CDT1-style pair difference (HUD median minus median of per-HUD matched-SPARC medians) is reported too.
- Same baryons, same radii, same V for every model. Form B (canonical / alt), MOND (a0 1.2e-10, same nu), Newton are
  recomputed on both samples by the same code.

## LCDM predictions (no per-object freedom; all numbers below fixed now)

g_LCDM(R) = g_bar(R) + G M_halo(< R) / R^2, with g_bar the identical baryonic Newtonian term above (point mass for
HUDs, rotmod components for SPARC). No adiabatic contraction. Halo mass M_Delta used as the halo (standard practice in
rotation-curve fits, e.g. Read+2017, Katz+2017); variant: x (1 - f_b), f_b = 0.157.

Halo-mass relations (each inverted with the halo mass function: P(log M_h | M) propto (dn/dlog M_h) x
N(log M - f(log M_h), sigma), dn/dlog M_h propto M_h^-0.9 at dwarf scale, grid log M_h 8.0-13.5):
- R1 Moster+2013 z = 0 (M200c): M*/M_h = 2N [(M_h/M1)^-beta + (M_h/M1)^gamma]^-1, log M1 11.590, N 0.0351,
  beta 1.376, gamma 0.608; sigma 0.15 dex in log M*.
- R2 Behroozi+2013 z = 0 (M_vir, Bryan-Norman Delta_vir 102.5 x rho_crit for Omega_m 0.31): log M* = log(eps M1) +
  f(log(M_h/M1)) - f(0), f(x) = -log10(10^(alpha x) + 1) + delta (log10(1 + e^x))^gamma / (1 + e^(10^-x));
  log eps -1.777, log M1 11.514, alpha -1.412, delta 3.508, gamma 0.316; sigma 0.218 dex.
- R3 Read+2017 isolated dIrr M*-M200 (rotation-curve calibrated, shown there to match SDSS-field abundance matching):
  OLS of log M200 on log M* over their 11 "clean" rows (Table 1, transcribed: NGC 6822 7.63e7 / 2.0e10; WLM 1.62e7 /
  0.83e10; DDO 52 5.27e7 / 1.2e10; DDO 87 3.3e7 / 1.13e10; DDO 154 0.835e7 / 1.26e10; DDO 210 0.068e7 / 0.068e10;
  NGC 2366 6.95e7 / 2.4e10; UGC 8508 0.764e7 / 0.63e10; CVnIdwA 0.41e7 / 0.17e10; DDO 126 1.61e7 / 0.58e10;
  DDO 168 5.9e7 / 2.1e10); scatter = residual rms in log M200 (drawn directly, no HMF weighting, since the fit is
  already M200 given M*). Fitted once, from Read's rows only, before any HUD comparison.
- R4 Padmanabhan, Refregier & Amara 2017 HI-halo relation (gas-rich route): M_HI = alpha f_Hc M (M / 1e11 h^-1)^beta
  exp[-(v_c0 / v_vir(M))^3], alpha 0.09, beta -0.58, log v_c0 1.56, f_Hc = 0.76 x 0.157, v_vir = sqrt(G M / R_vir)
  at Delta_vir 102.5; scatter 0.25 dex in log M_HI (ASSUMED: the paper gives the mean only; FRAGILE checks 0.15 / 0.40).
  Input M_HI is the object's HI mass (HUDs: Leisman; SPARC: M_HI).

Concentration: Dutton & Maccio 2014 (Planck, z = 0): log c200 = 0.905 - 0.101 log(M200 h / 1e12), log c_vir =
1.025 - 0.097 log(M_vir h / 1e12), h 0.7; lognormal scatter 0.11 dex. R2 uses the vir pair, the others the 200c pair.

Profiles: P1 NFW. P2 Di Cintio+2014b (DC14) by X = log10(M*/M_h) (each draw): alpha = 2.94 - log10[(10^(X+2.33))^-1.08
+ (10^(X+2.33))^2.29], beta = 4.23 + 1.34 X + 0.26 X^2, gamma = -0.06 + log10[(10^(X+2.56))^-0.68 + 10^(X+2.56)],
X clipped to [-4.1, -1.3]; c_DC14 = c_DM (1 + 0.00003 e^(3.4 (X + 4.5))); r_s = r_-2 / ((2 - gamma)/(beta - 2))^(1/alpha);
normalised so M(< R_Delta) = M_h (applied with M200c/c200, approximation stated). For R4 (no M*), X uses the object's
M*. Reported only (not in the word): Read+2016 coreNFW with R3 (r_c = 1.75 r_h, n = tanh(0.04 x 14 Gyr / t_dyn)).

Per object: 4000 draws (halo mass, concentration). g_pred,ref = median over draws of log g. Delta_LCDM = log g_obs -
log g_pred,ref. Eight graded combinations: {R1, R2, R3, R4} x {NFW, DC14}. Primary combination: R1 + NFW.

## Statistics (identical for every model)

Population median of Delta. Model probability: 20000 simulated populations; per object a predicted log g (a random
halo draw for LCDM; the single prediction for form B / MOND / Newton) plus N(0, s_i); simulated Delta_i relative to
the same reference; p_low = fraction of simulated medians <= observed median. PIT u_i = P(sim <= obs) per object, KS
test of u against uniform (reported). Analytic z of the median (reported when p_low = 0 in 20000).

## Words (per sample and model)

- FAILS LOW: p_low < 0.00135 and median Delta < -0.10. FAILS HIGH: p_low > 0.99865 and median > +0.10.
- FITS: 0.025 <= p_low <= 0.975. NO VERDICT: anything else.
- Headline LCDM word on a sample: the common word of all eight combinations; if they disagree, NO VERDICT (listed).
  Form B's word: canonical and alt must agree (the standing footing rule). Same rule shape for both sides.
- FRAGILE (primary R1 + NFW, and form B canonical): the word changes under any one variant: SHMR sigma x0.5 / x2;
  c scatter 0.16; c(M) normalisation -0.1 / +0.1 dex; HMF slope -0.8 / -1.0; halo x (1 - f_b); data-side shift equal
  to HIW1's most favourable corner (+0.228 dex in g_obs for every HUD row, applied to all models alike; approximate,
  HIW1 does not tabulate per-row corner values).

## What the HUDs would need (reported)

Per HUD: (a) M200 needed at the median c(M) (NFW, R1 mass definition) for g_LCDM = g_obs, and its percentile under
R1's P(M_h | M*); (b) c needed at R1's median M_h, and its percentile under the 0.11 dex lognormal; "none" if no c in
[1, 100] reaches g_obs (or baryons alone exceed it). Population: fraction of HUDs with PIT u < 0.05 under R1 + NFW
(LCDM expects 5 %), and the joint probability of the tail.

## Hand estimate (before any run)

HUD typical: M* ~ 6e7, M_HI ~ 1e9, M_b ~ 1.4e9, r_h ~ 3 kpc -> R ~ 9 kpc. R1: M_h ~ 10^10.5, c200 ~ 12, R200 ~ 65 kpc,
r_s ~ 5.5 kpc, M_NFW(< 9 kpc) ~ 0.21 M200 ~ 6e9. g_LCDM / g_N ~ 5.5; g_obs / g_N ~ 1.55 (Newton +0.19). So Delta_LCDM
~ -0.55 dex on HUDs, close to form B's -0.65: expected FAILS LOW. DC14 at X ~ -2.7 (maximum core) lowers M(< R) by a
factor ~1.5-2: Delta ~ -0.35 to -0.45. R4 (HI-halo) puts M_HI ~ 1e9 in M_h ~ 1e11: Delta ~ -0.8. SPARC matched dwarfs:
Delta_LCDM ~ -0.1 to -0.2 (outer points of dwarfs sit near or slightly below NFW+AM). Needed halo: ~8x less mass
inside R, i.e. M200 ~ 10^9.3-9.5 or c far below the 0.11 dex scatter.

## Known-answer checks (must pass before the result is read)

- KA1: HUD form B canonical per row reproduces hiw1_table.csv D_B_can_central to 2e-3 dex; median -0.647 +- 0.002.
- KA2: NFW + DM14 c_vir at M_vir = 1e12 h^-1 (Delta_vir 96.9, Bolshoi Omega_m 0.27) gives V_max within 7 % of
  Klypin+2011's Bolshoi V_max = 2.8e-2 (M_vir h)^0.316 km/s (173 km/s).
- KA3: NFW V_max / V200 at c = 10 equals sqrt(0.2162 c / f(c)) = 1.205 (Navarro+1997) to 0.5 %.
- KA4: DC14 at X = -4.1 is within 0.15 of (1, 3, 1) in each of alpha, beta, gamma.
- KA5: SPARC form B canonical on the matched set reproduces UDP1/CDT1 per-galaxy D_B to 1e-3 (udp1_table.csv).
- KA6 (self-test of the statistics): a synthetic HUD set drawn from R1 + NFW itself (same s_i) must give FITS.

## MUTATE (must bite)

Halo mass -> 0: every LCDM combination must equal Newton per row to 1e-12 on both samples, and the HUD LCDM median must
move to HIW1's Newton +0.190 (+- 0.002). A run in which MUTATE does not change the LCDM numbers is void.

## Amendments

Any change after this file is frozen goes in AMENDMENTS.md, dated, before the result it affects.
