# SPS5 blind second program: SPS4's action against raw KiDS-Legacy shear

2026-12-27. This is an independent program written from scratch. It used only SPS5's FROZEN_CRITERIA.md, SPS4's RESULT.md and the KiDS-Legacy public release. It did not open the main lane's scripts or outputs, SPS3's code or second program, or TTG1's and OVL1's code.
Information only. Adopts nothing. No gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## Headline (lowered fit: sigma8 may fall to 0.15, CMB prior 0.811 +- 0.02 paid)

d = chi2_min(SPS4) - chi2_min(Newton's web). Newton's web has chi2_min 417.02 (sigma8 0.806, log T_AGN 7.92, A_IA +0.39).

| footing | version | d lowered | d floored | best sigma8 | log T_AGN | A_IA | word (my rows) |
|---|---|---|---|---|---|---|---|
| canonical | a1 | **+569.0** | +569.0 | 0.469 | 7.30 (edge) | +1.34 | EXCLUDED |
| canonical | a3, eps 0.1 | **+592.5** | +592.5 | 0.470 | 7.30 (edge) | +1.26 | EXCLUDED |
| alt | a1 | **+629.7** | +629.7 | 0.446 | 7.30 (edge) | +1.44 | EXCLUDED |
| alt | a3, eps 0.1 | **+654.0** | +654.0 | 0.447 | 7.30 (edge) | +1.37 | EXCLUDED |

No lowered fit sits on sigma8 = 0.15 or reaches below 0.40, so lowered and floored give the same d (to 2e-4). Every model fit puts the feedback at its edge, log T_AGN = 7.30 (weakest feedback, the most small-scale power). The CMB prior costs 290 to 334 of chi2 in the model fits; the rest comes from the data (data chi2 684 to 731 against 414.4).

## Robust rows (lowered), and other rows

| footing / version | amplitude free (no CMB prior) | no alignment (A = 0) | n(z) priors twice as wide | half the extra | V12 (f_b halved) | a3 eps 0.01 | a3 eps 1 |
|---|---|---|---|---|---|---|---|
| canonical a1 | +239.2 | +580.8 | +555.4 | +230.5 | +381.2 | | |
| canonical a3 (0.1) | +263.6 | +602.9 | +578.3 | +244.1 | +401.3 | +595.4 | +587.3 |
| alt a1 | +256.8 | +642.1 | +615.3 | +266.7 | +430.8 | | |
| alt a3 (0.1) | +281.5 | +665.1 | +639.1 | +282.1 | +452.6 | +656.8 | +648.8 |

Each robust row is fitted against Newton's web fitted the same way (amplitude free: 416.90; no alignment: 420.02; wide n(z): 413.02). In the amplitude-free rows the best sigma8 is 0.40 to 0.42: the model's lensing power has the wrong shape as well as the wrong height.

**Word by the lines of section 4, from my rows: EXCLUDED for a1 and a3 on both footings.** Every d is far above 9. The robust "large scales only" row was NOT run. Of the rows that can make the word FRAGILE, I did the floored fit, V12 and a3 eps 0.01 and 1. All give EXCLUDED. I did NOT do V1 to V10 or DES Y1.

## R(k, z = 0.3) = P_lens / P_mm (k in 1/Mpc, comoving)

| row | k 0.1 | 0.3 | 1 | 3 |
|---|---|---|---|---|
| canonical a1 | 4.666 | 5.736 | 3.113 | 0.815 |
| canonical a3 eps 0.1 | 4.657 | 5.606 | 2.508 | 1.007 |
| canonical a3 eps 0.01 | 4.655 | 5.582 | 2.427 | 1.033 |
| canonical a3 eps 1 | 4.660 | 5.646 | 2.657 | 0.956 |
| alt a1 | 5.199 | 6.461 | 3.442 | 0.817 |
| alt a3 eps 0.1 | 5.188 | 6.307 | 2.742 | 1.038 |
| alt a3 eps 0.01 | 5.186 | 6.280 | 2.654 | 1.066 |
| alt a3 eps 1 | 5.191 | 6.352 | 2.905 | 0.983 |

At z = 0.3 the calm shell mass per unit volume is 0.545 (canonical) and 0.601 (alt) of the mean matter density. Hosts above 1e13 Msun hold 0.181 of all matter. On large scales R is about 4.7 to 5.2, because these shells are biased like their hosts. a1 and a3 have the same total calm mass in each host (the shell ends at 2 r_sp, where S = 1). They differ only in how the mass lies between r_sp and 1.5 r_sp, which shows near k ~ 1.

## Checks

- K3 (point host, step S, a0 = 1.2e-10): M_eff(<2 r_sp)/M = 3.704 (1e14 Msun, r_sp 1.2 Mpc) and 2.390 (1e15, 2.0 Mpc). This is the same for a1 and for a3 at eps 0.01, 0.1 and 1. The frozen sheet gives 3.70 and 2.39.
- Zero extra: R = 1 exactly, and d = 0.00 through the whole fit path.
- Newton's web chi2_min 417.02 (both fits), close to the harness's 416.5 that the frozen sheet quotes (my likelihood is not theirs).
- My CAMB sigma8 grid is exact to 4e-16 (As scaled).

## Method (short)

- **Halo model** (`r2_halo.py`, `r2_Rtables.py`). It uses colossus with h 0.6736, Om0 = (ombh2 + omch2 + omnuh2)/h^2 and sigma8 0.811 for the halo model. Mass function Tinker08 (200m), bias Tinker10, concentration diemer19 (200m), M200m from 1e8 to 1e16 Msun/h (241 points). NFW is truncated at R200m. The missing low-mass part of the 2-halo integral is put in so that it goes to 1 on large scales.
- **Hosts** (M200m >= 1e13 Msun). r_sp is colossus more15 (mean). M_N(<r) is the untruncated NFW mass inside min(r, r_sp). y_b = G f_b M_N / r^2 with f_b = 1/6.41. S is a smoothstep from r_sp to 1.5 r_sp. q is the root in [0, a0) of q^2/(a0 - q) + gamma (1 - S) q = y_b (by bisection; a1 is gamma = 0, a3 is gamma = 1 + 1/eps). M_k(<r) = r^2 S q / G on [r_sp, 2 r_sp] (physical radii, a0 constant in z), held constant beyond.
- **Shell Fourier transform.** The shell profile is u_x(k) = integral of dM_k/dr sinc(k r_comoving) dr, divided by M_k(r_out). Each halo's weight is (M u_NFW + M_k u_x)/rho_m, with the mean phantom left out of the background. P_lens is the 1-halo term sum of n W^2 plus the 2-halo term P_lin (sum of n b W)^2. P_mm is the same with M_k = 0. R = P_lens/P_mm on 16 redshifts (0 to 3.5) and 121 k values (1e-4 to 100 /Mpc). R is held constant outside the k range.
- **Matter power** (`r2_hmcode_table.py`). It uses CAMB 1.6.6 with halofit_version mead2020_feedback, H0 67.36, ombh2 0.02237, omch2 0.1200, mnu 0.06, ns 0.965, flat. The table runs over sigma8 0.15 to 1.00 (step 0.05) and log T_AGN 7.3, 7.55, 7.8, 8.05, 8.3, with z 0 to 3.5 (50) and k up to 60 /Mpc, extrapolated as a power law above that. It is interpolated with cubic splines in sigma8 and log T_AGN.
- **Likelihood** (`r2_like.py`). The data are the release's xi+ and xi- with its 378 x 378 covariance. The mask keeps xi+ with ANG >= 2 arcmin and xi- with ANG >= 4 arcmin: 357 points. Limber is evaluated at k = (l + 0.5)/chi, for l from 1 to 2e5. Hankel transforms use J0 and J4, averaged over each angular bin (edges 2 to 300 arcmin, log-spaced, weight theta).
- **n(z).** The release histograms (NZ_SOURCE) are shifted as n(z - dz_i) and normalised. The shift prior is Gaussian with mean L m, where L = chol(Nz_covariance) and m are the uncorr_bias means, and covariance Nz_covariance.
- **Alignment.** NLA with F(z) = -A C1 rho_crit Om / D(z) and C1 rho_crit = 0.0134, no z power. The GI term is weighted by sqrt(R); the II term is not weighted by R.
- **Free parameters.** sigma8, log T_AGN in [7.3, 8.3], A_IA in [-6, 6] and six dz. chi2 = data + dz prior + ((sigma8 - 0.811)/0.02)^2. Minimisation uses L-BFGS-B from 6 (lowered) or 4 (floored) sigma8 starts x 2 alignment starts, then a Powell polish.

## Problems and limits

- No shear-calibration (m) parameters. I assume the release covariance carries them.
- I used the bin-averaged theta weight rather than the release's pair counts.
- The II term is taken without R. The frozen sheet names only the GI rule.
- The "large scales only" robust row, V1 to V10, DES Y1, the control row (SPS1's action) and the mutations of section 6 were not run here.
- Every model fit sits at the weakest-feedback edge (log T_AGN 7.30).
- The fitted A_IA rises to about +1.3 to +1.4 in the model fits, from +0.39 for Newton's web.
- The R tables use sigma8 = 0.811 throughout. The halo model is not re-run at the fitted sigma8.

## Files

`r2_halo.py`, `r2_hmcode_table.py`, `r2_Rtables.py`, `r2_like.py`, `r2_run.py`, `r2_summarize.py`; outputs `r2_fits.json` (every fit), `r2_result.json` (d, words, R, checks), `r2_R_diag.json`, logs `r2_*.log`. Caches are in `cache_r2/` (not to be committed).
