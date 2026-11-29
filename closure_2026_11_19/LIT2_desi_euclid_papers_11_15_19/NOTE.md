# LIT2: DESI and Euclid papers on arXiv, 2026-11-14 to 2026-11-19

This sweep follows LIT1 (`closure_2026_11_14/LIT1_desi_euclid_week_literature/NOTE.md`) and does not repeat its items.
Sources checked:
- the arXiv API, sorted by submission date, for "Euclid", "DESI", "MOND", "Milgrom", "Tully-Fisher" and "ultra-diffuse" (the queries for wide binaries, cluster weak lensing, rotation curves and MW halo mass hit the rate limit, so those topics were checked by listing title only);
- the astro-ph.CO and astro-ph.GA past-week listings (about 11-12 to 11-18);
- the 11-19 "new" listings for astro-ph.CO, astro-ph.GA and gr-qc;
- the full-text HTML of four papers;
- one web search for priority.

Look-ups are PROVISIONAL because a summarising model read them. Open the abstract before citing any number. This note adopts nothing, and no scorecard row (`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`) changes because of it.

## Priority check: risk LOW

- No paper in the window derives a0 from the dark-energy density, has a0 track rho_DE(z), or cites the framework.
- The only exact hit for a0 = c^2 sqrt(Lambda/32 pi) = (c/2) sqrt(G rho_DE) is the project's own record, Zenodo 10.5281/zenodo.20721540 (2026-06-16, "de Sitter Gauge"). It is already in the README DOI index.
- Beraldo e Silva (2611.21732) and Jiang (2611.20141) were read in HTML (the first 100k characters). Neither mentions MOND or modified gravity.
- No MOND, Milgrom, Tully-Fisher or UDG abstract appeared on arXiv from 11-13 to 11-19 (searched by abstract). No wide-binary title appeared either (searched by title only). The newest MOND abstract is from 11-05.
- Limit: arXiv has no full-text citation search.

## Data-access facts that change plans

- **FastSpecFit DR2 (2611.22914, Moustakas+70, 11-17)** is the DR2 VAC paper: 38 M targets, 0 < z < 4, stellar velocity dispersions, non-parametric SFHs and stellar masses. It also documents the EDR and DR1 catalogues.
  - The paper states that DR2 is "scheduled for public release in the first part of 2027". The DR2 VAC is NOT public now; DR1 v4.0 is the public one, as already used in EUC5-A3.
  - A dispersion is "direct" only when the peak-to-peak Delta chi^2 is at least 25 on a 50 to 500 km/s grid, which needs rest-frame 3800 to 4900 A (z below about 1). Otherwise it is a FALLBACK of 150 km/s (VDISP_NOMINAL) with VDISP_IVAR = 0.
  - Any dispersion lane must drop VDISP_IVAR = 0 rows, or those rows become a hidden prior.
- **Euclid DR1 PHZ physical properties (2611.16444, v2, cross-listed 11-19).** These are per-source stellar masses (Chabrier IMF) from NNPZ trained on COSMOS2020. The photometry is total Kron flux in VIS and NIR, colour-scaled from 2xFWHM apertures, and the catalogue is in the Euclid Archive System.
  - This is a stellar mass for ECLIPSE lenses that does NOT come from the circular lens-modelling mask, so it avoids the in-mask trap behind EUC17 and EUC19.
  - Caveats: lensed arcs are blended into the lens's Kron flux, and they are blue. The visible text gives no numbers for scatter at log M* > 11, and the PHYS_PARAM_FLAGS cut is needed.
- **AstroVink-TREX (2611.17894, 11-13).** A network that separates lens light, source light and contaminants for every DR1 ECLIPSE model; about 3,000 were checked by experts and 39 failed. The text found here does not mention a public release of masks or lens-light photometry.

## Papers in the window (relevant ones first)

| arXiv | Date | Content | Public data | Scorecard / test |
|---|---|---|---|---|
| 2611.21732 Beraldo e Silva+11 | 11-16 | MW mass with the LMC in N-body runs. In the quadrant l > 0, b > 0 the halo is relaxed, and a radial-velocity-only estimator M_vr recovers the total MW+LMC mass to within 5 % at 30 to 200 kpc. Applied to DESI-MWS DR1 BHBs (4,161 after cuts; 131 in 50 to 60 kpc after removing Sgr): **M(<60 kpc) = 7.5 (+3.0 / -2.2) e11 Msun** (MW+LMC). Separating the LMC needs tracers beyond 100 to 120 kpc (Gaia DR5 with DESI Run 2 or 4MOST). | DESI DR1 MWS BHB VAC (public). Sgr track on GitHub (abystrom/apex-likelihood-fitting). Simulations not stated as released. | Rows 27 / 28. A new estimator that sidesteps the equilibrium and LMC bias that the RRL / RAW lanes fought. In SI, v_c = 232 km/s at 60 kpc; the -1 sigma value, 5.3e11, gives 195 km/s. |
| 2611.20141 Jiang+8 | 11-15 | ETG total density slope from the lens-redshift distribution, using about 200 lenses with z_l, z_s, theta_E and sigma. gamma = 2.00 (+0.07 / -0.15) at z < 0.5, 1.96 at 0.5 to 0.6, 1.81 (+0.17 / -0.21) at 0.6 to 1.0. | Table 1 lists only the additions to Chen+2019 (161 base); no URL. No stellar masses. | Rows 39 / 40 only indirectly. Total-mass only, so no power against Newton plus anything. |
| 2611.22914 Moustakas+70 | 11-17 | FastSpecFit DR2 VAC paper (see above). | DR2 VAC early 2027; DR1 / EDR VACs public. | Blocks DR2-dispersion lanes until 2027. |
| 2611.20166 Euclid DSPL | 11-15 | 84 double-source-plane candidates (11 Gold). | Already read in full 11-19 (see the project's DSPL reference). | Moves no row (same as before). |
| 2611.14635 Mancera Pina+11 (FRIDA I) | 11-10 (in the past-week list; not in LIT1) | MeerKAT / VLA HI of 12 gas-rich UDGs: Sigma_HI(R) profiles extend 7 to 30 kpc, median inclination 43 deg. Rotation curves are deferred to later papers. | HI profiles in the paper; cubes not stated. | Row 36 family (UDGs). Baryonic gas models now; a kinematic test only when FRIDA II gives v(R). Gas-rich UDGs sitting off the BTFR is a known MOND pressure point. |
| 2606.27853 v2 Espejo Salcedo+20 (MSA-3D) | v2 posted 11-18 / 19 | 30 JWST/NIRSpec rotation curves at 0.5 < z < 1.7 (24 golden). f_DM(R_e) = 0.73 (0.49 to 0.84); the stellar TF slope is 3.8 +/- 0.5, and normalisation differs between surveys. | 30 pages of supplementary material (rotation curves and models), probably in the paper. | Rows 8 / 26 (discs below v*, a0(z)). Not used to fit the law. |
| 2611.23104 Tsaprazi+5 | 11-17 | Growth from the clustering of 85,818 DESI Legacy clusters at z = 0.1 to 0.4: f sigma8 = 0.45 +/- 0.08 (z_eff 0.28), or 0.52 +/- 0.03 with tight AP priors. Consistent with GR in the fiducial cosmology. | The cluster catalogue is public (Wen & Han-type). | Growth sector only, and tied to the fiducial cosmology. No row. |
| 2611.17420 Euclid | 11-12 | Ablation of the ECLIPSE CNN (training set, JPEG vs FITS, ensembling on 67 M cutouts). | None new. | Selection systematics for 39 / 40 (completeness at high recall). No row. |
| 2611.17894 Euclid AstroVink-TREX | 11-13 | Automated lens / source segmentation (see above). | Not stated. | A possible future source of lens-light masses for 39 / 40. |
| 2611.16444 Euclid PHZ | 11-12, cross-listed 11-19 | DR1 physical properties (see above). | Euclid Archive System. | Rows 39 / 40 input (stellar mass). |
| 2611.17960 Euclid | 11-13 | NISP spectroscopic-redshift performance; 98.5 % agreement with DESI DR1 in EDF-N. | DR1 SIR products. | A possible route to lens / source z for ECLIPSE (still few sources). |
| 2611.16504 Euclid | 11-12 | First NISP emission-line maps (COSMOS PV, 0.4 < z < 0.9), with projected velocity gradients. | PV data. | Not yet rotation curves. No row. |
| 2611.16109, 2611.17040, 2611.16486, 2611.22887, 2611.21896, 2611.15740 | 11-12 to 11-17 | Euclid DR1 shapes of star-forming galaxies, survey status, astrometry, Q1 radio AGN, ultracool dwarfs. | Various. | None. |
| 2611.23411 Feliciano-Souza+12 | 11-17 | Orbits for 52 M stars (Gaia DR3 plus nine spectroscopic surveys including DESI DR1). | Catalogue (orbits integrated in an assumed Newtonian MW potential). | Disc only (out to 17 kpc), so the potential is assumed. No row. |
| 2611.23636 Bailey+82 (Redrock) | 11-17 | DESI redshift fitter; 98 % for BGS / LRG on DR2. | Code. | None. |
| 2611.18557 / 2611.18558 Gallavotti+1 | 11-13 | Non-parametric Omega_X(a), mu, Sigma. Broad maximum of the effective DE density near z of 0.5 to 0.7 (a phantom crossing); a mild low-z enhancement of mu / Sigma. | Not stated. | Row 26 context: under the law a0 tracks rho_DE(z), so a bump in rho_DE at z of about 0.6 would mean a0(z) is not monotone. Cosmology inputs only. |
| 2611.19117, 2611.23340, 2611.23906, 2611.17374, 2611.16629, 2611.24900 | 11-12 to 11-18 | Reconstructions of evolving DE from DESI DR2 BAO (PINN, thermodynamic, two-field, Hubble-running, kinessence, axion-like). | None. | Context for a0(z) only. |
| 2611.16687 Julio+3 | 11-12 | MW satellite pairs: 53 % pairing vs 17 to 27 % in HESTIA ΛCDM analogues; M31 typical. | Tables. | A ΛCDM small-scale tension. Not a row. |
| 2611.14734 Zinn+5 | 11-10 | Outer Virgo Overdensity from 256 RRL at about 85 kpc, a large non-stream structure. | Machine-readable table. | A contamination flag for 80 to 90 kpc halo bins (rows 27 / 28). |
| 2611.18487 Srivastava+8 | 11-13 | Deep-learning cluster mass maps from HST optical imaging (CLASH). | Not stated. | Row 20 only if it is applied to Euclid later. Trained on ΛCDM simulations, so it is not framework-native. |

Not found in the window:
- no new DESI DR2 public data (DR2 is still locked);
- no DESI peculiar-velocity / Tully-Fisher paper;
- no Euclid shear (still June 2027, per LIT1);
- no new cluster weak-lensing profile, DF2 / DF4 kinematics, or wide-binary paper.

## Ranked lanes (none launched)

1. **MW total mass in the relaxed quadrant (rows 27 / 28).**
   - Data: the public DESI DR1 MWS BHB VAC, restricted to l > 0, b > 0, with Sgr removed using the Byström track.
   - Statistic: Beraldo e Silva's M_vr in shells 30-40, 40-50 and 50-60 kpc (and 60-80 kpc if the counts allow). Compare it with the law's M(<r) for the framework's MW baryon model, in the ACTUAL-FIELD external-field convention.
   - Power against Newton on baryons: trivially yes, because baryons alone give about 6e10 Msun against the 7.5e11 measured. That is not news.
   - Power of the law against ΛCDM: WEAK. The error at 50 to 60 kpc is about 35 %. An illustrative isolated simple-nu number (M_b = 6e10, a0 = 0.94e-10) is 4.1e11, about 1.5 sigma below the central value. The real estimator also counts the LMC, and the frozen form must be used, not this sketch.
   - The estimator's slope assumption (alpha = 1 or 0.5) is a fragility to carry.
   - The decisive version (subtracting the LMC: the law predicts a small LMC dynamical mass where ΛCDM predicts 1 to 2e11) needs tracers beyond 100 kpc, so it is NOT possible before Gaia DR5. It is worth pre-registering now.
2. **ECLIPSE lens stellar mass from the PHZ total (Kron) flux (rows 39 / 40).**
   - Data: cross-match ECLIPSE grade A (modelling success class) to the DR1 MER / PHZ catalogue in the Euclid Archive System, with PHYS_PARAM_FLAGS = 0.
   - Statistic: re-run the EUC17-style ceiling and wide-lens split with M*_PHZ in place of the in-mask mass. Red-team arc contamination by comparing with the in-mask mass and with the I_E-colour offset.
   - It can change the input to rows 39 / 40 (the trap that LIT1 / ECLIPSE D confirmed).
   - Power to separate the law from Newton: LOW. Inside theta_E the acceleration is many times a0 (the 11-19 Jackpot rings are at 13 and 8 a0), so the law is close to Newton there. The row tests the framework's ceiling, not the law-versus-Newton difference.
3. **a0(z) against MSA-3D (rows 26 / 8).**
   - Data: the MSA-3D v2 supplementary rotation curves and baryon models for 24 golden discs at 0.5 < z < 1.7.
   - Statistic: the law with a0 tracking rho_DE(z) against a0 fixed, on the curve beyond R_e. Use the paper's own baryon models and its baryonic-mass-scale systematic.
   - Probable verdict: NO POWER (most points are at g of a0 or more, and f_DM depends on the mass scale), but it is cheap. Do not use Gallavotti's bump as an input; it is a cosmology reconstruction.
4. **FRIDA UDGs (row 36 family).**
   - Now: only Sigma_HI(R), which gives the baryon (gas) curve for 12 gas-rich UDGs, so the law's prediction can be frozen BEFORE FRIDA II publishes rotation curves.
   - Statistic: v_law(R) at the last HI point, from gas plus stellar mass.
   - Power: high when the kinematics arrive. Gas-rich UDGs that sit below the BTFR are a known MOND pressure point, and the law and Newton plus a halo differ there by large factors. A prediction frozen now would be blind.
5. **Jiang 2611.20141 lens compilation, or FastSpecFit DR2 dispersions.** NO POWER now. The compilation is total mass from sigma and theta_E with no stellar masses, which every single-metric theory fits equally. The DR2 dispersions are not public until early 2027. Record this; do not launch.
