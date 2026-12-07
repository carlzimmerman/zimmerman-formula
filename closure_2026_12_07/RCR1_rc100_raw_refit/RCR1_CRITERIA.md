# RCR1 FROZEN CRITERIA: RC100 read with halo-free baryons and the law, no NFW halo

Written and committed alone before `rcr1.py` exists and before any outcome value is scored. TEST lane: adopts
nothing, relabels nothing, edits no other lane's file. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2) are graded side by side, never pooled. kappa = 1/2 FITTED.

## Why
RCZ1 (`../RCZ1_rc100_constant_a0_test/`) read RC100 (Nestor Shachar et al. 2023, ApJ 944, 78) through the table's
M_baryon and f_DM(R_e). Both come out of one joint kinematic fit with NFW halos (RCZ1 RESULT, data-systematics
reading). RCR1 asks the same questions without that fit's baryon/halo split. It predicts the total circular speed at
R_e from halo-free baryons and compares it with the table's V_circ(R_e). The total at R_e is pinned by the rotation
curve, whatever the halo model.

## Step 1, data availability (go/no-go): GO, on Table B1 alone
- Per-galaxy curves (web look-up 2026-12-07, see `FETCH_LOG.md`; nothing downloaded): RC100's 1D v(R), sigma(R) are
  NOT public (plotted only, no data statement, no author release). Public: KMOS3D reduced cubes (3.2 GB, flux, noise and
  PSF only, no kinematics) and SINS/zC-SINF AO cubes (3.8 GB, 35 galaxies). SINS seeing-limited cubes are on request,
  and NOEMA/ALMA/LBT products were not found. dysmalpy's test data hold 1D profiles of two RC100 galaxies (GS4 43501,
  EGS4 24985), not documented as the RC100 extraction. Rebuilding curves from cubes (beam-smeared forward models for
  about 60 of 100 galaxies) is a lane of its own, not this one.
- Halo-free baryon inputs ARE in Table B1. The paper, Section 3 "Priors": M* is from SED fitting (Wuyts et al. 2011
  procedure, Chabrier IMF, flat LCDM with H0 = 70, Omega_m = 0.3). M_gas is from the Tacconi et al. (2020) scaling
  given z, M* (and offset from the main sequence). M_baryon,init = M* + M_gas is the fit's prior centre. Disc R_e and
  inclination are "in most cases" fixed from HST photometry. Table B1 carries z, delta log(SFR/SFR_MS) and log M*.
  So the paper's own halo-free baryon prior can be rebuilt per galaxy.

## Not blind (disclosed)
Read before freezing: RCZ1's RESULT (its f_DM-based numbers), its FROZEN_CRITERIA and FETCH_LOG, the paper text.
One outcome row was seen in RCZ1's outcome.csv (first galaxy, V_circ 240 +- 48 km/s). `rcr1_split.py` was written
and run before this file was committed. It prints row counts only (100 / 100, 0 dropped). No V_circ value was
summarised, plotted or compared with any prediction.

## Inputs (from `inputs.csv`, made by `rcr1_split.py` from RCZ1's raw Table B1, sha256 0e1f7a2b...82bee6)
Per galaxy: z, dMS = delta log(SFR/SFR_MS), log M*_SED, R_e (+- err), and log M_bulge_kin / log M_baryon_kin
(kinematic fit outputs; used ONLY as the bulge fraction B/T, see below).

## Baryons (halo-free)
- M* = 10^(log M*_SED), as tabulated (Chabrier, H0 = 70 distances).
- Gas, Tacconi et al. 2020 (ARA&A 58, 157) molecular-gas scaling:
  log mu_gas = A + B (log10(1+z) - F)^2 + C dMS + D (log M* - 10.7),
  with A = +0.06, B = -3.33, F = +0.65, C = +0.51, D = -0.41 (Tacconi et al. 2020, Table 2b, "all (error weighted)";
  no further term; main sequence Speagle et al. 2014, read as the table's dMS).
  M_gas = mu_gas M* (helium included as in the source). HI inside R_e is neglected, as in the paper.
- M_bar = M* + M_gas. B/T = min(10^(log M_bulge_kin - log M_baryon_kin), 1) from the table. It is used as a shape
  fraction only (the paper fixes B/T in method A from the kinematics, so it is not halo-free). Information row: B/T = 0.
  M_bul = B/T x M_bar, M_disc = M_bar - M_bul.
- Geometry at R = R_e, as in RCZ1: thin exponential disc (R_d = R_e / 1.678, Freeman) plus a Hernquist bulge with
  a = 1 kpc / 1.8153. g_b = V_d^2 / R + G M_bul / (R + a)^2.

## Law prediction
nu(y) = 1/2 + sqrt(1/4 + 1/y), y = g_b / a0(z). This is the standing law g^2 / (a0 + g) = g_N (STANDING.md).
a0(z) = a0 E(z)^p, p in {0, 1}, E(z) = sqrt(Omega_m (1+z)^3 + Omega_L), Omega_L = 0.6847 (as RCZ1).
V_law = sqrt(g_b nu R_e). Information row: RCZ1's kernel nu_RAR = 1/(1 - exp(-sqrt y)).

## LCDM rival, a prediction (no fitted halo)
- Halo mass: Moster, Naab & White 2018 (MNRAS 477, 1822; EMERGE), Table 8, "All Galaxies" stellar-to-halo relation
  (the one RC100 itself uses for its M_vir prior and its SMHM rows). Integrated efficiency
  m* / (f_b M) = 2 N [(M/M1)^-beta + (M/M1)^gamma]^-1, f_b = 0.0484 / 0.308 = 0.1571. Rows (z: log M1, N, beta, gamma):
  0.5: 11.86, 0.18, 1.67, 0.58; 1.0: 11.98, 0.19, 1.53, 0.59; 2.0: 11.99, 0.19, 1.46, 0.59; 4.0: 12.07, 0.20, 1.36, 0.60.
  The four parameters are interpolated linearly in z between rows. Inverted for M from M* by bisection on the branch
  M in [1e10, 1e15] M_sun (monotone there). No scatter term. The source's masses are virial (Bryan & Norman 1998),
  peak, Planck h = 0.6781, Chabrier. They are used here as M200c of the present halo (the stated simplification).
  Not done: a mass-definition conversion (information row: M200c = 0.85 M_vir).
- Concentration: Dutton & Maccio 2014 NFW, Planck: log10 c200 = a + b log10(M200 / (1e12 h^-1 M_sun)),
  a = 0.520 + (0.905 - 0.520) exp(-0.617 z^1.21), b = -0.101 + 0.026 z, h = 0.7.
- R200 from M200 = (4/3) pi 200 rho_crit(z) R200^3, rho_crit(z) = 3 H(z)^2 / (8 pi G), H0 = 70, Omega_m = 0.3
  (the paper's cosmology). Uncontracted NFW: V_DM^2(R) = V200^2 [ln(1+cx) - cx/(1+cx)] / (x [ln(1+c) - c/(1+c)]),
  x = R / R200.
- V_LCDM = sqrt(V_bar^2 + V_DM^2) with the same baryons as the law. No a0, so the same LCDM numbers stand beside
  each footing.

## Residuals and statistics
- r_i = log10 V_obs,i - log10 V_pred,i. V_obs = table V_circ(R_e), including the data team's pressure-support
  correction (their assumption, named).
- sigma_i^2 = (sigma_Vobs / (V_obs ln 10))^2 + sigma_pred,i^2. sigma_pred,i is the std of log10 V_pred over 2000
  seeded MC draws: log M* +- 0.15 dex (SED, per galaxy), log mu_gas +- 0.25 dex (scaling scatter), R_e Gaussian with
  the table error, truncated at 0.1 kpc. Weights w_i = 1 / sigma_i^2, per model.
- D_abs = weighted mean r. D_diff = weighted mean r (z >= 1.5) minus weighted mean r (z < 1.5).
- sigma_boot: 5000 bootstrap resamples (seeded). Registered systematics, recomputed per model and footing, half the
  difference of the + and - shifts, added in quadrature:
  - D_abs: log M* +- 0.10 dex (all galaxies; SED zero point), A +- 0.20 (gas zero point), and geometry
    (half the thin minus spherical difference; spherical as RCZ1: g = G (M_disc/2 + M_bul (R/(R+a))^2) / R^2).
  - D_diff: log M* +- 0.10 dex at z >= 1.5 only, and B +- 0.40 (the redshift curvature of the gas scaling).
- z = D / sigma_tot, sigma_tot = sigma_boot (+) sigma_sys.

## Words (per footing; never pooled)
- G1, law level (p = 0, D_abs): |z| < 2 -> LAW CONSISTENT AT R_e; |z| >= 2 -> LAW MISSES (sign printed: + means the
  law under-predicts V).
- G2, constant vs Hubble-tied a0 (as RCZ1, on D_abs and on D_diff separately): |z_0| < 2 and |z_1| >= 2 -> CONSTANT
  a0 STANDS, HUBBLE-TIED DOES NOT; |z_0| >= 2 -> CONSTANT a0 FAILS ON THIS FOOTING (the print says whether
  |z_1| < 2); both < 2 -> NOT SEPARATED.
- G3, law vs LCDM prediction (D_abs, law p = 0 against LCDM): |z_law| < 2 and |z_LCDM| >= 2 -> LAW CLOSER;
  the reverse -> LCDM CLOSER; both < 2 -> NOT SEPARATED; both >= 2 -> BOTH MISS.
- A statistic whose mock controls (below) fail gives NOT EVALUABLE in place of its word.

## Known-answer controls (run first, before any read)
- K0: RCZ1's numbers on RCZ1's inputs. Importing RCZ1's code (not running its score), the point estimates must give
  canonical D_abs(p=0) = +0.0690 and alt D_diff(p=1) = -0.0961 to +-0.0005. Fail -> lane stops.
- K1: the gas scaling by hand at z = 1, log M* = 10.7, dMS = 0: printed beside the code value, must agree to 1e-6.
- K2: NFW at M200 = 1e12 M_sun, c = 10, z = 0: V_DM(R200) = V200 = sqrt(G M200 / R200) to 1e-6.
- K3: the inverted SMHM gives back M* to 1e-4 dex for 5 test masses.
- K4: law limits: nu -> 1 at y >> 1 (y = 1e6: |nu - 1| < 2e-6) and nu -> y^-1/2 at y << 1 (y = 1e-6, ratio within 1e-3).

## Mock controls (200 mocks each, real inputs and real errors; V_obs drawn from the stated model plus Gaussian noise)
- C1, law p = 0 planted: median |z_0| < 1 and median |z_1| >= 2 on that statistic, for G2.
- C2, law p = 1 planted: median |z_1| < 1 and median |z_0| >= 2, for G2.
- C3, LCDM planted: median |z_LCDM| < 1 and median |z_law,p=0| >= 2 on D_abs, for G3; and C1 checked on G3 the other
  way (median |z_LCDM| >= 2 when the law is planted).
A statistic and footing whose controls fail are NOT EVALUABLE for that word. The real read is still printed beside it.

## MUTATE twin (planted rise; separate outputs `rcr1_MUTATE.out`, `rcr1_MUTATE.json`)
The real V_obs at z >= 1.5 are multiplied by 10^0.06 (a planted rise of 0.06 dex). D_diff for the law at p = 0 must
then read |z| >= 2 on both footings (CAUGHT). If it does not, the D_diff grader is NOT TRUSTED on that footing, and
the real D_diff words become NOT EVALUABLE.

## Information rows (no words)
nu_RAR kernel; B/T = 0; spherical geometry; distances moved to Planck (M* x (70/67.4)^-2, R_e x (70/67.4)^-1; the
law's footings are Planck-based); the table's kinematic M_baryon in place of M* + M_gas (law only); median
log(M_baryon_kin / M_bar_free) (how far the NFW fit moved the baryons from the prior); per-model chi^2 / N;
LCDM with M200c = 0.85 M_vir.

## Lean
`RCR1.lean` checks every word from the printed z and control medians (hundredths, `decide`, no sorry, no axiom).
`RCR1_MUTATE.lean` claims the planted rise is NOT caught, so it must fail (exit 1).

## One read
`rcr1.py score` reads `outcome.csv` once, writes `score.out` and `rcr1.json`, and refuses a second run.
Changes after this commit go in `DEPARTURES.md`, dated, beside the original.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
