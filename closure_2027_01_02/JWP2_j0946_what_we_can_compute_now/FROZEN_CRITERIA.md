# JWP2 FROZEN CRITERIA: what can be computed for the J0946+1006 perturber before JWST GO 12088

Date: 2027-01-02. Committed alone, before any JWP2 script or number. Information only: nothing here changes the sealed CFG667 (CFG672) rules or grid,
which stay the scoring lines for GO 12088. kappa = 1/2 FITTED; footings (canonical 9.3603e-11, alt 1.1312e-10) never pooled; the law is the
programme's nu_mono, read from CFG4_common as in CFG667.

## Inputs (read from the papers, stored in _external_data/jwp2_j0946_papers/, not re-fitted)
- Lens: z_l = 0.222, inner source z_s = 0.609, inner ring radius 1.43" (Vegetti et al. 2010, sec. 3), smooth slope close to isothermal (gamma' ~ 2.2).
  Cosmology as He et al. 2025 (Planck 2015): 1" = 3.69 kpc, D_L = 1136.8 Mpc (checked against astropy Planck15 within 1 per cent, else stop).
- Perturber: position (-0.651, 1.040)" from the lens centre (Vegetti et al. 2010), so projected R = 1.227" = 4.53 kpc.
- Perturber light (He et al. 2025, luminous model, F814W): L = 2.5 (+0.7 / -0.5) x 10^8 L_sun, half-light radius 0.77 kpc, M(<1 kpc) = 10^8.9 (10^8.1 to 10^10.0 at 95 %).

## A. The host's pull (the external field the sealed cap left out)
Host actual field at 3D radius r from a singular isothermal sphere with the ring as Einstein radius: g_ext(r) = theta_E c^2 D_s / (2 pi D_ls r)
(D angular-diameter distances). r from R (largest field) to 2R. The law's Newtonian host field solves nu(y_N) y_N = g_ext/a0.
Two readings of the law inside an outside field, both shown, neither chosen: (i) ALIGNED: internal pull = [nu(y_N,i + y_N,e)(y_N,i + y_N,e) - nu(y_N,e) y_N,e] a0;
(ii) TOTAL: internal pull = nu(y_N,i + y_N,e) g_N,i. Output: Q_max with the host's pull at the sealed points (0.3 kpc / 5.8e8, 0.6 kpc / 1.1e9, 1 kpc / 10^8.9).
Words: the cap TIGHTENS if Q_max with the host is below the sealed Q_max at every point and reading (expected by the algebra: nu falls with the pull).

## B. He et al.'s light against the law
Light inside projected 1 kpc from a Sersic profile with R_e = 0.77 kpc, n in {0.5, 1, 2}. Stellar M/L in F814W the law then needs:
Upsilon_need = M_b(<1 kpc) / (f_gas L(<1 kpc)), M_b from the law (isolated, and with the host's pull, both readings), f_gas = 1 (no gas) to 1.25 (gas 20 %),
at M(<1 kpc) = 10^8.9 and at its 95 % ends. Reference band for old stellar populations in rest-frame r/i (F814W at z = 0.222 is rest ~0.66 um):
Upsilon = 1.5 to 3.5 (Chabrier to Salpeter-like; a band stated now, from the usual colour-M/L relations, not re-derived).
Words at the median mass, per reading: FITS if Upsilon_need lies in 1.5 to 3.5; NEEDS HEAVY STARS if above 3.5; NEEDS LIGHT STARS if below 1.5.
Also shown (no word): the forward prediction M(<1 kpc) = nu M_b for Upsilon in {1.5, 2.5, 3.5}, against 10^8.9 (+1.1 / -0.8).
Stated now: ordinary cosmology with dark matter also fits this light (He et al.); nothing in B is evidence for the law over it.

## C. NIRCam brightness
The stellar mass the law needs is given as a number for the GO 12088 team's population fit to be set against. Apparent magnitudes in NIRCam filters need a
stellar-population model that is not installed here; only the F814W magnitude of He et al.'s light is computed (AB, solar M_F814W = 4.52, no k-correction,
stated as rough). No NIRCam magnitude is claimed.

## Checks
K1 distances against He et al.'s 3.69 kpc/" and 1136.8 Mpc; K2 with the host's field set to zero, A gives the sealed Q_max to 1e-3; K3 nu -> 1 (a0 -> 0)
gives Q_max = 1 and Upsilon_need = M_lens/L; MUTATE: host field x 100 must make Q_max -> 1 within 1 %.
