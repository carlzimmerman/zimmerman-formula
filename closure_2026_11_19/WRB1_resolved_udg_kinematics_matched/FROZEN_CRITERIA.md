# WRB1 FROZEN CRITERIA (2026-11-19): resolved HI kinematics with kinematic inclinations, UDG-like vs matched normal dwarfs

TEST lane, not blind. Frozen before any residual is computed (only column names, row counts, number of rotation-curve
points per galaxy and the distance histogram of the WALLABY kinematic table were looked at). sha256 of this file in
CRITERIA_SHA256.txt. Adopts nothing; no scorecard change. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.360324825027975e-11, alt a0 =
1.1312035414413022e-10 m/s^2 (UDP1's A0), graded separately, never pooled.

## Question

CDT1 named the decisive test of the HUD wall: with RESOLVED rotation curves and KINEMATIC inclinations, are UDG-like
galaxies slower than normal dwarfs matched in M_b and R / r_M (r_M = sqrt(G M_b / a0))?

## Data (public)

Set A (primary, homogeneous): WALLABY PDR2 kinematic models (CASDA TAP table AS102.wallaby_pdr2_kinematic_models_v01,
303 galaxies; contains the pilot-DR1 models). Per galaxy: kinematic centre, inc_model +- e_inc_model (3D tilted-ring fit),
qflag_model, rotation curve rad / vrot_model / e_vrot_model, deprojected HI surface density sd_fo_model on rad_sd.
Distance: dist_h of the WALLABY PDR2 source catalogue (row with the same name; first row whose team_release matches,
else the first). HI mass: that row's log_m_hi.
Optical: Siena Galaxy Atlas 2020 (SGA-2020.fits). Match: nearest SGA ELLIPSE centre (RA, DEC) within 30 arcsec of the
kinematic centre (ra_model, dec_model). Unmatched galaxies are dropped (no optical size).
Photometry (primary): ellipse curve-of-growth totals G_COG_PARAMS_MTOT, R_COG_PARAMS_MTOT and the r-band half-light
semi-major axis R_SMA50, axis ratio BA; Galactic extinction from the TRACTOR EBV with A_g = 3.214 EBV, A_r = 2.165 EBV.
If any of these is not positive, the Tractor model is used (FLUX_G, FLUX_R with MW_TRANSMISSION, SHAPE_R, BA from
SHAPE_E1/E2). Tractor everywhere is a bracket.

Set B (replication): SPARC (Lelli+2016, on disk) with its own mass models and its own (mostly HI tilted-ring) inclinations,
Q <= 2, inc >= 30 deg, at least 3 points; outer statistic on the last 3 points exactly as UDP1 / CDT1 (V_bar^2 =
V_gas|V_gas| + 0.5 V_disk^2 + 0.7 V_bul^2, M_* = 0.5 L_3.6, M_b = M_* + 1.33 M_HI).

Reported only (no word): the literature resolved UDGs already on the record (HIW1 resolved file, UD1 AGC 114905).

## Quantities (SI inside the code)

- R_e (kpc) = R_SMA50 (arcsec) x D; circularized R_e,c = R_e sqrt(BA).
- Stellar mass: log(M_*/L_r) = 1.097 (g - r)_0 - 0.306 - 0.093 (Bell+2003, Kroupa), M_sun,r = 4.65, colour clipped to
  [-0.1, 1.0]. M_b = M_* + 1.33 M_HI (WALLABY log_m_hi).
- Central SB: <mu_g>_e = g_0 + 2.5 log10(2 pi R_e,c^2 [arcsec^2]) + 10 log10(1 + cz/c) (cz from vsys_model);
  mu_g,0 = <mu_g>_e - 1.124 (exponential profile).
- Baryonic Newtonian field (Set A), applied identically to both classes: stars = razor-thin exponential disc, R_d =
  R_e,c / 1.678, mass M_*; gas = razor-thin disc with surface density 1.33 sd_fo_model(rad_sd) (linear interpolation,
  zero beyond the last rad_sd point, constant inward of the first). g_N(R) by the Hankel-transform solution of the thin
  disc. The gas profile is used as given (its integral is reported against 1.33 M_HI; not renormalised).
- Law (form B, as CDT1 for rotating rows): g_B = gl(g_N / a0) a0, gl(y) = y/2 + sqrt(y^2/4 + y) (no external field; the
  record's no-EFE choice for rotation-curve rows). Twins: Newton g = g_N; constant-a0 MOND = same kernel at a0 = 1.2e-10.
- g_obs = V_rot^2 / R. Per-galaxy statistic D = mean over the OUTER points of log10(g_obs / g_law) (dex in g; the
  velocity residual log(V_obs / V_law) = D / 2 is reported alongside). OUTER = the last 3 rotation-curve points with
  R > 0, V > 0 (Set A and Set B alike). Position x = R_out / r_M with R_out the mean radius of those points.

## Selection

Set A: qflag_model = 0; inc_model >= 30 and <= 85 deg; at least 3 curve points; matched SGA counterpart; finite
dist_h > 0; g_N > 0 at every outer point.
- UDG-like: R_e,c >= 1.5 kpc AND mu_g,0 >= 24.0 mag / arcsec^2.
- Normal-dwarf control: mu_g,0 < 23.5 AND log M_b <= 10.3 (any size).
- Neither (23.5 <= mu_g,0 < 24, or diffuse but R_e,c < 1.5 kpc): not used.
Set B (SPARC): R_e = Reff (3.6 um); stellar central surface density Sigma_*,0 = 0.5 SBdisk (Msun / pc^2).
- UDG-like: Reff >= 1.5 kpc AND Sigma_*,0 <= 10 Msun / pc^2 (mu_g,0 ~ 24 at M/L_g ~ 1).
- Control: Sigma_*,0 >= 20 Msun / pc^2 AND log M_b <= 10.3.

## Matching and statistic (per set, per footing)

For each UDG-like galaxy u: controls c with |log M_b,u - log M_b,c| <= 0.3 and |log10(x_u / x_c)| <= 0.15 (CDT1's
window). If none, u is unmatched (counted, not used). Per matched u: d_u = D_u - median(D_c over its matches).
Delta = median over matched u of d_u. 95% CI: 4000 bootstrap resamples of BOTH the UDG-like set and the control set
(re-matching each time), seed 11. Twins computed identically (reported).

## Words (per set; footing words must agree, else NO VERDICT (FOOTING))

- UDG-LIKE LOW REPLICATES: Delta <= -0.20 dex and CI upper < -0.10 dex.
- NO DIFFERENCE AT FIXED M_b, R/r_M: CI lower > -0.30 dex and CI upper >= -0.10 dex (excludes half the -0.64 HUD-to-
  SPARC gap and more).
- NO VERDICT: anything else, or fewer than 8 matched UDG-like galaxies (power).
Lane word: Set A's word if Set A has power; if Set A has no power, Set B's word tagged "(SPARC only)". If both have power
and their words differ, NO VERDICT (SETS DISAGREE).

## FRAGILE rule

The word carries FRAGILE if it changes under any single bracket: (1) every inclination at i + e_inc_model; (2) at
i - e_inc_model; (3) UDG-like at i + e and controls at i - e (UDG-like slowest), and the reverse cross; (4) M_*/L +- 0.2 dex; (5) qflag_model <= 1; (6) Tractor photometry everywhere; (7) cz > 2000 km/s only
(Hubble distances); (8) UDG-like defined by size at mass instead: R_e,c >= 1.5 kpc and log R_e,c at least 0.25 dex above
the Theil-Sen log R_e,c - log M_* relation of the Set A control sample; (9) outer = all points with R >= 0.5 R_last.
Set B brackets: (4) and (9).

## Reported, not graded

Residual vs kinematic inclination within the UDG-like set (and within controls): Spearman rho with permutation p
(10000), Theil-Sen slope of D vs inc. Delta for Newton and constant-a0 MOND twins. Gas-profile mass vs 1.33 M_HI.

## Known answers

KA1: the thin-disc Hankel solver reproduces Freeman's exponential-disc curve to 1 % over 0.2-6 R_d. KA2: mutation
(kernel nu = 1, `--mutate`): every form-B D equals the Newton D to 1e-9. KA3: Set B's form-B D for SPARC rows equals
CDT1 / UDP1's own per-row value (udp1_table.csv D_B_can / D_B_alt) to 1e-3 dex.
