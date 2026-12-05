# DR4LA1 TABLE.md: assumptions inside published Gaia DR4 numbers, paper by paper

**PROVISIONAL.** Every page was read through a web page summariser (WebFetch) on 2026-12-05, HTML or abstract pages
only; no PDF, data file or archive was opened. Each L or N item below was read twice on the page (two fetches with
different questions) unless marked otherwise; "NOT READ" marks a field this lane could not see. Numbers are as the
pages state them and are provisional until a person reads them in the source. Nothing here grades a paper or a model,
and nothing here says the data favour any model.

Classes (FROZEN_CRITERIA.md section 2): **L** LCDM-specific; **N** Newtonian / GR dynamics with a mass or kinematic
model, not LCDM-specific; **A** astrometric or astrophysical calibration; **R** raw function of positions,
parallaxes, proper motions, radial velocities and their covariance. A headline number carries the strongest class
present inside it (L > N > A > R). Items used only to interpret a number, not to produce it, are marked
"(interpretation only)" and do not raise the number's class.

L and N items are numbered L1, L2, ... and N1, N2, ... in table order; the second pass (RESULT.md) draws from them.

---

## Class 1, DR4 data stated

### 2612.06165 Gaia Collaboration (Klioner et al.), "Global patterns in the quasar proper motions" — READ (HTML in four parts; parts 0-100k were author list only)

1. **Measures.** Solar System barycentre acceleration from the l = 1 spheroidal VSH term of 1,677,317 Gaia-CRF4 quasars
   (G* <= 20.5): |g| = 5.83 +- 0.14 uas/yr, |a| = (2.69 +- 0.06) x 10^-10 m/s^2, a_X (to the Galactic centre)
   = 8.46 +- 0.20 km/s/Myr, direction (l, b) = (358.2 +- 1.7, -3.2 +- 1.9) deg (Table 2, Sect. 4.1); GW limits
   h70^2 Omega_gw <= 0.0028 (single source) and <= 0.0073 (background) (Sect. 6.3, Eqs. 21-22); a cosmological
   proper-motion term below sensitivity (Sect. 5).
2. **Assumptions.**
   - R: VSH least-squares fit with each source's covariance, l_max = 10, bootstrap errors (Sect. 3, 4.1). No Galactic
     mass model, potential, halo or cosmological parameter enters the glide fit (read twice: Sect. 3/4.1 at offsets
     100k and 120k).
   - A: Gaia-CRF4 source selection (classifiers + external quasar catalogues + astrometric filter), magnitude cut
     G* <= 20.5, kappa = 3 clipping (Sect. 2, App. A); ICRS-to-Galactic rotation constants; frame rotation (toroidal
     dipole) fitted and not reported.
   - **N1 (interpretation only):** the magnitude is called "significantly higher than expected" from the theoretical
     considerations of Gaia Collaboration 2021 Sect. 4, and the direction is said to depart from "(simple) models" of
     the Galactic potential towards the LMC/SMC (Sect. 4.1). No expected number is printed in this paper. The expected
     value lives in the EDR3 paper (record's QAC4 B.6: 4.80 +- 0.08 uas/yr from R0, the Sgr A* proper motion and
     V_sun, i.e. a circular-orbit centripetal reading). Not used to produce Table 2.
   - **L1:** the two GW energy-density limits are quoted as h70^2 Omega_gw (Sect. 6.3; App. B.1 defines the
     closure-density normalisation): an H0 normalisation enters the unit. The strain-type quantity behind it is H0-free.
     The glide is not affected.
   - A (Sect. 5 only): the cosmological proper-motion term uses the Planck 2020 CMB dipole and Cosmicflows-4 /
     HECATEv2 distances in Mpc; the adopted H0 / Omega_m, if any, is NOT READ (not stated in the text seen). Including
     the term moves the glide components by < 0.003 uas/yr (Sect. 5).
3. **Model-neutral re-read.** Table 2 (glide vector, errors, correlations) is directly usable; it is R + A. A full
   table of all VSH coefficients was not seen (Fig. 6 shows powers per degree); the CRF4 source list is in the archive.
4. **Record rows.** QAC1, QAC3, QAC4, QAC5, GLN1.

### 2612.03621 Akhmetov, Crosta, Lattanzi et al., "Low-frequency stochastic GW background searches with Gaia DR4" — READ (HTML 0-100k of 117k)

1. **Measures.** Glide from VSH to l_max = 20 on 1,590,581 quasars: pixelised Galactic 5.594 +- 0.110 uas/yr in the text
   (Table 2: 5.595 +- 0.105), acceleration (2.577 +- 0.051) x 10^-10 m/s^2 towards (l, b) = (355.4, -4.5) deg;
   individual-source amplitudes 5.74-5.78 (Sect. 4.2, Table 2). Quadrupole strain about 0.5-1.3 x 10^-11 (Sect. 4.3).
2. **Assumptions.**
   - R: VSH fit, individual or HEALPix NSIDE 64 pixels; no potential, halo or LMC model in the estimate (read twice).
   - A: CRF4 sample selection, pixel weighting.
   - **N2 (interpretation only):** the about 6.4 deg offset of the glide from the Galactic centre "may reflect" a
     non-axisymmetric potential, with the LMC's pull named via the EDR3 paper's estimate (Sect. 4.2). Hedged; not
     tested in the paper.
   - **L2:** Omega_gw tabulated in units of 10^-3 h70^-2 (Table 3, Sect. 4.3; formula from Gwinn et al. 1997); the
     characteristic strain h_c is quoted alongside and is H0-free.
3. **Model-neutral re-read.** Table 2 (glide components per configuration) usable directly. Note the record's
   `QAC4` already flags the spread between configurations (5.59 to 5.78 uas/yr).
4. **Record rows.** QAC1 context, QAC4 entry 15.

### 2612.03531 Gaia Collaboration (Clementini et al.), "Classical pulsating stars, a gold mine..." — READ (HTML 80k-280k of 317k; 0-80k author list, 280k-317k not read)

1. **Measures.** Distances for 221,013 RR Lyrae, 4,154 classical Cepheids, 5,992 Miras (Tables 8-10); RR Lyrae halo
   number-density power-law slopes -2.93 +- 0.05 (2-15 kpc), -4.4 +- 0.3 (about 22-40 kpc), -10.2 +- 0.4
   (100-140 kpc) (Sect. 4.1, Fig. 14); metal-rich RR Lyrae v_phi gradient about +62 +- 12 km/s/dex with mean rotation
   about 180 km/s at 7 < R < 9 kpc, |Z| < 3 kpc (Sect. 4.3.3, Table 4); flattening to about 200-250 km/s beyond
   R about 8 kpc (as read; no table seen for that statement).
2. **Assumptions.**
   - A: distances from PW / PWZ relations with zero points calibrated on DR4 parallaxes corrected with the
     Lindegren et al. 2026 bias recipe (RR Lyrae, Cepheids); Miras anchored on an assumed LMC distance modulus
     18.477 +- 0.026 (Pietrzynski et al. 2019) (Sect. 3, Sect. 5); extinction from light-curve Fourier parameters /
     GSP-Phot (Sect. 3).
   - A: solar position and velocity, astropy v4.0 defaults: R0 = 8.122 kpc, z0 = 20.8 pc, v_sun = (12.9, 245.6, 7.78)
     km/s (Sect. 4 intro; read twice). Enters every Galactocentric v_phi.
   - A: no selection function or completeness correction is stated for the density slopes (read twice; NOT READ beyond
     280k characters).
   - **N3:** the McMillan (2017) potential, rescaled to the adopted solar position and velocity, is used for orbital
     integrals (E, L_z) of 16,111 RR Lyrae with DR4 radial velocities, to show the GSE clump (Sect. 4.2, Fig. 18).
     McMillan 2017 has an NFW-form halo whose parameters were fitted to data in that paper (LCDM-shaped form,
     parameters fitted; from the cited paper, not read on this page). It does not enter the density slopes
     (Sect. 4.1, from star counts); whether it enters the eccentricities of Figs. 19-21 is NOT READ.
3. **Model-neutral re-read.** Published: per-star distances (Tables 8-10) and heliocentric Cartesian X, Y, Z,
   V_X, V_Y, V_Z where an RV exists (Tables 11-13). These are R + A and can be confronted with any potential.
   Not published as far as read: the binned density profile and v_phi tables behind Fig. 14 / Table 4 beyond the
   table values, and any selection function.
4. **Record rows.** OCR1 (RR Lyrae outer slope, Cepheid disc curve).

### 2612.04025 Gaia Collaboration (Jimenez-Arranz, Fouesneau, McMillan et al.), "From the Magellanic Clouds to M31 and M33" — READ (HTML 100k-160k; 0-100k author list)

1. **Measures.** Disc-model fits (Table 4): LMC rotation amplitude v0 = 76 (+7/-3) km/s, r0 = 2.7 (+0.4/-0.1) kpc,
   inclination 28.5 (+5.7/-2.8) deg, systemic pm (1.843, 0.347) mas/yr (systematic errors only); M31 v0 = 221
   (+210/-21 stat, +12/-11 sys) km/s, i = 80.0 deg; M33 v0 = 108 (+21/-27 stat, +0/-3 sys) km/s, i = 56.7 deg;
   SMC medians only, radial expansion pattern (Sect. 4.1, 4.4).
2. **Assumptions.**
   - A: fixed distances: LMC 49.5 kpc (Pietrzynski 2019), SMC 62.8 kpc (Cioni 2000), M31 785 kpc (McConnachie 2005),
     M33 840 kpc (Kam 2015 per Table 4 note; Table 1 names Breuval 2023: the page is inconsistent) (Sect. 2-4).
   - A: foreground removal by neural networks; LMC/SMC training on Gaia Object Generator simulations (a Galaxy-model
     mock); M31/M33 trained on real data (Sect. 2.2, App. B).
   - **N4:** kinematic disc model: flat rotating disc, rotation about the centre, no net radial or vertical flow,
     parametric rotation curve v_phi(R) = v0 [1 + (r0/R)^alpha]^(-1/alpha) (Sect. 4.1; read twice). Kinematic, not a
     mass model: no halo, potential, mass or cosmology enters (read twice).
   - **N5:** for M31 and M33, systemic line-of-sight velocities fixed (-300, -180 km/s) and rotation-curve shape fixed
     (r0 = 6.85 and 1.47 kpc, alpha = 2) to "approximately literature-consistent values" (Sect. 4.1, Table 4; read
     twice; source of r0 NOT READ). The quoted v0 depends on these. Second pass: the page gives r0 in degrees,
     0.5 deg (M31) and 0.1 deg (M33); at the fixed distances these are 6.85 and 1.47 kpc, so the two reads agree.
3. **Model-neutral re-read.** Best-fit parameters (Table 4) and bin layouts (Table 5) are given; whether binned
   rotation curves are released (Sect. 7) is NOT READ.
4. **Record rows.** None named by the scans.

### 2612.06135 Shipp, Ferguson, Arora et al., "Beas: a stellar stream discovered in Gaia DR4" — READ (HTML, full)

1. **Measures.** Distance 17.2 +- 0.3 kpc ((m-M) = 16.18 +- 0.04), length about 55 deg, summed members 1280 +- 27,
   M* = (1.7 +- 0.2) x 10^4 Msun, progenitor M_total = (1.4 +- 0.4) x 10^7 Msun, pericentre 13.7 (+0.4/-0.5) kpc,
   apocentre 20.5 (+1.1/-0.8) kpc, e = 0.20 (Sect. IV-V, Table 1).
2. **Assumptions.**
   - A: MIST isochrone CMD fit with RR Lyrae distance priors; BHB absolute-magnitude relation; SFD dust map; Chabrier
     IMF for M*; astropy v4.0 Galactocentric frame (Sect. III-IV).
   - **N6:** orbit fitted in the McMillan17 potential with Agama (Sect. V; read twice). Halo form not described on
     the page (McMillan 2017 uses an NFW-form halo with fitted parameters; from the cited paper).
   - **N7:** LMC as a moving truncated NFW halo, 1.5 x 10^11 Msun, scale radius 10.8 kpc, values from Vasiliev,
     Belokurov & Erkal 2021, Milky Way reflex included (Sect. V; read twice). LCDM-shaped form; whether the cited
     paper's scale radius comes from a concentration-mass rule is NOT READ (if it does, this item is L).
   - **N8:** progenitor total mass from particle-spray models matched to the stream width 0.76 +- 0.04 deg (Sect. V;
     read twice); no subhalo or stellar-to-halo-mass prior.
   - Sensitivity: no alternative potential and no no-LMC run reported (read twice).
3. **Model-neutral re-read.** Member catalogue, track polynomials and frame definition on Zenodo 10.5281/zenodo.24774191
   (stated; not opened). The track and 6 RVs and 10 BHB distances are R + A; the peri/apocentre and progenitor mass
   are N.
4. **Record rows.** None named by the scans.

### 2612.06229 Funakoshi, Kawata, Thorsbro, "The vertex deviation of young giants with Gaia DR4" — READ (HTML 0-100k of 127k)

1. **Measures.** Vertex-deviation maps of 12,899 young giants; sign changes near R about 7.5, 8.5, 10, 12.5 kpc
   (Sect. 4); pattern-speed upper limit Omega_p < 26 km/s/kpc (Sect. 5.2).
2. **Assumptions.**
   - R/A: distances from bias-corrected parallaxes (Lindegren 2026 recipe), uniform 0-15 kpc distance prior;
     stellar parameters from Andrae et al. 2023 (XGBoost on APOGEE); R0 = 8.277 kpc, z_sun = 20.8 pc,
     v_sun = (11.1, 251.5, 8.59) km/s (Sect. 2-3). Maps come from spline velocity-moment fields, no potential (read
     twice).
   - **N9:** the Omega_p limit assumes a flat rotation curve with V_c = 239 km/s (V_phi,sun minus 12.24 km/s), a
     rigidly rotating trailing spiral and corotation beyond 9.4 kpc (Sect. 5.2, Eq. 17; read twice).
   - **N10 (interpretation only):** test-particle model of a two-armed density wave following Dehnen 2000 (App. B);
     its potential is NOT READ.
3. **Model-neutral re-read.** No binned tables published as far as read; maps only.
4. **Record rows.** None.

### 2612.03738 Gaia Collaboration (Castro-Ginard et al.), "Star clusters: detection, dynamics and stellar variability" — READ (HTML 100k-300k of 352k)

1. **Measures.** 50 anticentre clusters (11 new); 131 GCs with about 400,000 members (p > 0.7); GC mean RVs agree with
   Baumgardt & Hilker 2018 to 0.16 +- 1.63 km/s (Sect. 9); OC radial-velocity ridge pattern for 4,119 OCs (Sect. 6).
2. **Assumptions.** A only: DBSCAN / pyUPMASK membership, per-star parallax bias subtracted, PARSEC isochrone ages with
   Fitzpatrick extinction law (Sect. 2-4, 7). No potential, profile fit, dynamical mass, tidal radius or dark matter
   in the sections read (read twice: 100k-200k and 200k-300k). Reported dispersions are member spreads, not
   intrinsic dispersions (Sect. 4). Solar parameters for Sect. 6: NOT READ.
3. **Model-neutral re-read.** Membership, mean parameters, metallicities, ages tables (App. A, Tables 1-3, 7).
4. **Record rows.** None (GC outskirts rows had no DR4 study, per DR4LIT4).

### 2612.03619 Gaia Collaboration (Kervella et al.), "High-accuracy dynamics of the nearest stars" — READ (HTML 90k-290k of 326k)

1. **Measures.** 359 sources within 10 pc; Proxima tangential velocity to about 33 cm/s; sub-percent model-independent
   mass ratios; 19 exoplanet-compatible photocentre orbits (abstract, Sect. 3-5).
2. **Assumptions.**
   - R: linear / acceleration / jerk astrometric models with perspective acceleration (Sect. 3); mass ratios
     "completely model-independent" (Sect. 4.1).
   - **N11:** total masses of resolved systems from the Keplerian orbit (period and semi-major axis, Kepler's third
     law) with a jointly fitted barycentre parallax (Sect. 4.1; read twice: abstract + Sect. 4.1).
   - A: masses of single main-sequence stars from the Mann et al. 2015 K_s mass-luminosity relation (Sect. 2-3,
     first read only).
   - Galactic acceleration and jerk not listed (Sect. 3.5); whether Table 6 "astrophysical radial accelerations" are
     corrected for a Galactic model: NOT READ.
3. **Model-neutral re-read.** Main data table (App. A, Table 6) with epoch-astrometry solutions.
4. **Record rows.** None.

## Class 1, DR4 use not stated or no DR4 data (ABSTRACT ONLY)

| id | what the abstract says | assumptions named | DR4 numbers |
|---|---|---|---|
| 2612.05975 omega Cen IMBH | Keplerian orbits of 5 fast stars around an IMBH, 4.5 (+1.2/-0.7) x 10^4 Msun | N (Kepler around a point mass) | data sources not named in the abstract: NOT READ |
| 2612.04488 GD-1 spur | particle-spray cluster in a static MW-like potential plus a parent dwarf's time-dependent dark-matter halo | N; the dwarf halo's mass and profile source (simulation or not) NOT READ | none stated |
| 2612.05283 halo from DM experiments | spherical isotropic equilibrium halo reconstructed from a local velocity distribution | N (equilibrium DF) | no Gaia data |
| 2612.03078 RAR origin | anisotropic stresses in GR, no universal acceleration scale | theory; no data | none |
| 2612.01848 triple contamination | triple detectability for wide-binary samples (about 6 % undetectable; about 18 % and 10 % in two DR3 samples) | gravity law of the simulated triples NOT READ on the abstract page | none (DR3 samples) |

## Class 2 read for distance scales, priors or selections

| id | read | what fixes a scale, prior or selection | class of the items | L / N items |
|---|---|---|---|---|
| 2612.05719 resolved pairs (Dsilva et al.) | abstract + HTML 0-200k | **N12:** linear-motion (LN) pairs rejected when the orbital velocity implies M1 + M2 > 100 Msun, via the Kepler relation v_orb = 2 pi [(M1+M2)/a]^(1/2) with a = rho / parallax and v_orb >= Delta mu / parallax (App. C.1, Eqs. 14-17, Fig. 27 caption; Sect. 4.4, 6.1; read twice). An upper limit on physical acceleration for DA/DJ pairs (Sect. 4.4, 6.5): the value "10 au/yr^2" was seen once and NOT FOUND on the second read. Model choice by BIC; no Galaxy-model mock for chance alignments (read). | A + N | N12 |
| 2612.03650 mass-luminosity (Babusiaux et al.) | abstract + HTML 60k-160k | **N13:** dynamical masses from SB2 mass functions with astrometric or eclipsing inclinations, and from Keplerian orbits of resolved pairs (BINARYS) (Sect. 2-3; read twice); distances = inverse bias-corrected parallax; no isochrone or MLR prior on the masses (PARSEC only for comparison) | N + A | N13 |
| 2612.04623 astrometric binaries (Arenou et al.) | abstract (via DR4LIT4; not re-opened here) | Keplerian orbital and acceleration solutions; masses for NSS in nss_masses | N (Keplerian), A | none recorded (read once only, via the record's scan) |
| 2612.03167 astrometric solution (Hernandez et al.) | HTML 60k-245k (Sect. 7.5 not reachable) | A: a Galactic-model prior (Michalik et al. 2015) on parallax and proper motion for sources failing the six-parameter criteria, only positions kept (Sect. 3); colour prior for secondary solutions. Sect. 7.5's subtraction of an expected 5 uas/yr Galactic acceleration from validation maps is in the record's QAC5 PDF read only: NOT READ by this lane. | A | none (the 5 uas/yr item NOT READ here) |
| 2612.02792 catalogue validation (Fabricius et al.) | HTML 0-100k of 228k | A: star counts and astrometric maps compared with the Gaia Object Generator (Galaxy-model mock) (Sect. 3.4, 4.6); external checks with clusters, El-Badry 2021 wide binaries, Hipparcos, Cepheids, HST GC proper motions. No potential or kinematic model (read). Headlines: tentative parallax bias about -60 uas; HST pm errors underestimated about 1.3x; NSS factor 4. | A | none |
| 2612.03434 bottom of the main sequence (Sarro et al.) | abstract + HTML 60k-160k | A: distance posteriors "following" Bailer-Jones et al. 2021 with the same priors (a Galaxy-model prior in that paper, from the cited paper, not read on this page); multiplicity flag criteria NOT READ | A (Galaxy-model prior) | none |
| 2612.06011 C-MetaLL XI (Ripepi et al.) | abstract | H0 is an output (72.65 km/s/Mpc), not an input; zero-point counter-correction with an N(0, 3) uas prior | A | none |
| 2612.06191, 2612.04723, 2612.04810 | via the record's scans only | content, frame tie | A | none |

Other class 2 and all class 3 ids in PAPERS.md: title only from the scans (not opened by this lane); no distance
scale, prior or selection with a Galaxy or cosmology model was named in the scans for them.

## DR4-era Zenodo records (class 1)

### Zenodo 10.5281/zenodo.24791930, Lanciano, DR4 wide-binary likelihood scores — record page READ twice

1. **Measures.** Delta logL against Newton on DR4: +18.16 (T_max), +14.44 (K5c), +14.16 (chain, a0 = cH0/6),
   +11.13 (local reading); 167,301 El-Badry et al. 2021 pairs linked through dr3_neighbourhood (73.6 % one-to-one);
   16,579 dropped for missing values.
2. **Assumptions.**
   - **N14:** likelihood evaluated against forward simulations of each hypothesis, Newton one of them (read twice; the
     second read notes the page never says in words that the Newtonian reference itself was simulated).
   - **N15:** the T_max ceiling 1.455 G is said to come "from the Galaxy, not from a fit" (read twice); the Galaxy
     model behind it is NOT READ.
   - **L3 (inside the alternative hypothesis, not the data):** a0 = cH0/6 evaluated at H0 = 67.4 and 73.04
     km/s/Mpc; both reported (read twice).
   - A: non-single stars not removed; masses, eccentricities, triples, chance alignments, distances: NOT READ (not on
     the record page; in the archive, not opened).
3. **Model-neutral re-read.** Programs and logs published; Gaia extracts not included (hashes given).
4. **Record rows.** DR4AN2 (direction dipole), DR4UG1.

### Zenodo 10.5281/zenodo.24797495, Albon, DR4 wide-binary pre-registration with one disclosed statistic — READ twice

1. **Measures.** D = -0.033 [-0.190, +0.165] on 1,223 pairs inside 250 pc, below its registered minimum (no decision).
2. **Assumptions.** **N16:** D compares normalised speeds along and across "the projected Galactic acceleration"
   (read twice); the Galactic acceleration model for that direction is not named (NOT READ). The boost test (not
   run) uses a mixture with hidden triples and an eccentricity distribution (A); code-validation mocks not described.
3. **Model-neutral re-read.** No pair catalogue published.
4. **Record rows.** DR4AN2.

## Pre-DR4 number the record leans on (one read, outside Part A)

- **1810.09466 Eilers et al. 2019** (abstract): v_c(R_sun) = 229.0 +- 0.2 km/s (2-5 % syst.), slope -1.7 +- 0.1 km/s/kpc,
  from the Jeans equation in an axisymmetric potential (N); distances from a data-driven spectrophotometric model (A);
  the dark halo enters only the later mass estimate (M_vir 7.25 x 10^11 Msun, rho_DM 0.30 GeV/cm^3), which carries
  whatever halo form the paper used (NOT READ). Read once; this item is not in the second-pass draw (Part B).
- Gaia EDR3 2021 expected glide (record QAC4 B.6, not re-read here): R0, the Sgr A* proper motion and V_sun turned
  into a centripetal acceleration V^2/R0, i.e. a circular-orbit (N) reading.

## New papers from one listing search per topic (2026-12-05)

arXiv searches, newest first, generic wording ("Gaia DR4" with: rotation curve; dark matter; wide binaries; stream;
globular cluster; escape velocity; vertical; acceleration). New ids not in the scans: **2612.03559** "Gaia DR4 -
Specific processing and validation of all-sky RR Lyrae and Cepheid stars - The Cepheid sample" (class 2; NEW; not
opened) and **2612.04329** slowly pulsating B stars from DR4 and TESS (class 3; NEW; not opened). No new DR4 rotation
curve, vertical force, escape speed, halo mass or wide-binary paper. The arXiv search index seemed to stop near
2612.06xxx (the next daily listing is dated 7 December).

## Fetch log (2026-12-05, about 17:50-18:00 UTC; every fetch through the summariser)

| URL | what was read |
|---|---|
| arxiv.org/html/2612.06165v1 | 0-100k (author list), 100k-200k, 120k-220k (second read), 200k-290k |
| arxiv.org/html/2612.03621 | 0-100k twice |
| arxiv.org/abs/2612.04025 ; arxiv.org/html/2612.04025v1 | abstract; 0-100k (author list), 100k-160k, 130k-160k (second read) |
| arxiv.org/html/2612.03531 | 80k-180k, 180k-280k, 150k-250k (second read) |
| arxiv.org/html/2612.06135 | full, twice |
| arxiv.org/html/2612.06229 | 0-100k, twice |
| arxiv.org/abs/2612.03619 ; arxiv.org/html/2612.03619v1 | abstract; 90k-190k, 190k-290k |
| arxiv.org/abs/2612.03738 ; arxiv.org/html/2612.03738v1 | abstract; 100k-200k, 200k-300k |
| arxiv.org/abs/2612.05975, 2612.04488, 2612.05283, 2612.03078, 2612.01848 | abstracts |
| arxiv.org/abs/2612.03650 ; arxiv.org/html/2612.03650v1 | abstract; 60k-160k |
| arxiv.org/html/2612.02792 | 0-100k |
| arxiv.org/abs/2612.05719 ; arxiv.org/html/2612.05719v1 | abstract; 0-100k, 100k-200k |
| arxiv.org/html/2612.03167 | 60k-160k, 160k-215k, 215k-245k (Sect. 7.5 not reached) |
| arxiv.org/abs/2612.06011 ; arxiv.org/abs/2612.03434 ; arxiv.org/html/2612.03434v1 | abstracts; 60k-160k |
| zenodo.org/records/24791930, zenodo.org/records/24797495 | record pages, twice each |
| arxiv.org/abs/1810.09466 | abstract |
| arxiv.org/search/ (8 queries listed above) | result lists |

No page contained text addressed to the reader as instructions.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
