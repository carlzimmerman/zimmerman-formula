# LIT3: the four topics LIT2 could not search, plus DESI / Euclid papers missed, 2026-11-05 to 2026-11-19

Follows LIT1 (`closure_2026_11_14/LIT1_desi_euclid_week_literature/NOTE.md`) and LIT2
(`closure_2026_11_19/LIT2_desi_euclid_papers_11_15_19/NOTE.md`); items listed there are not repeated.
Adopts nothing; no scorecard row (`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`) changes from this note.
Nothing here touches the Gaia DR4 pre-registration.

## Method and limits

- The arXiv export API rate-limited again (HTTP 429 / 503 on 5 of 6 topic queries), so the sweep used the **full
  November 2026 monthly listings** (one request each, paced): astro-ph.GA (467 entries), astro-ph.CO (326),
  astro-ph.SR (320), gr-qc (590), physics.gen-ph (32). Every title with ID >= 2611.06 (about 11-04 onward; 762 astro-ph
  titles) was keyword-screened; 28 abstracts were then read via two id_list API calls; one full text (2611.15528) was
  read in HTML.
- Not scanned: astro-ph.HE, .IM, .EP, .SR cross-lists not in the three lists; arXiv has no full-text citation search.
  Web search (4 queries) returned nothing in the window for any of the four topics.
- Look-ups are PROVISIONAL (a summarising model read the full text); open the abstract before citing a number.

## Priority check: risk LOW (unchanged)

- No title in astro-ph.GA / CO / SR, gr-qc or physics.gen-ph from 11-04 to 11-19 mentions MOND, Milgrom, an
  acceleration scale or a0, except Combes 2611.08702 (already in LIT1).
- None of the 28 abstracts read derives a0 from rho_DE, ties a0 to dark energy, or cites the framework. The
  UGCA 320 paper (2611.15528, full text read) does not mention MOND, the RAR or the BTFR at all.

## Topic 1: wide binaries / Gaia low-acceleration tests

No wide-binary gravity test appeared in the window (title screen of all three astro-ph lists). Two adjacent papers:

| arXiv | Date | Content | Public data | Row | Power vs Newton / LCDM |
|---|---|---|---|---|---|
| 2611.15913 Nagpal+7 | 11-11 | N-body (Newtonian) sims of wide binaries (a > 1e3 AU) on Sun-like Galactic orbits over 9 Gyr: Galactic tide + encounters ionise many, preferentially low-mass pairs; survivors' eccentricity distribution relaxes from mildly superthermal to near thermal; predictions aimed at Gaia DR4 / DR5. | Not stated | 38 (systematic only) | NONE as a gravity test. Relevant as a population systematic: a near-thermal eccentricity prior and mass-dependent ionisation both shape the v_tilde distribution that wide-binary tests fit. Note for after 12-02; do not change the frozen DR4 record. |
| 2611.19048 Chulkov+5 | 11-14 | Gaia DR3 "multipeak fraction" > 5 % flags sub-arcsec companions: 11 of 18 nearby M dwarfs resolved by speckle; all six at 6-8 % unresolved. | Speckle results in paper | 38 (systematic only) | NONE. A possible extra hidden-companion (triple) flag; small sample. Record only. |

## Topic 2: cluster / group weak lensing to large radius, splashback

**Nothing new in the window.** No stacked cluster shear profile, no splashback measurement, no DESI x Legacy / HSC /
KiDS / DES cluster-lensing paper (title screen; the abstract query that did succeed, "weak lensing AND cluster", gave
only methods / cosmology papers: 2611.21733, 2611.21226, 2611.19899, 2611.18211). Euclid shear is still June 2027 (LIT1).

| arXiv | Date | Content | Public data | Row | Power |
|---|---|---|---|---|---|
| 2611.08630 Oguri+27 (VENUS) | 11-05 | JWST strong-lens models of 60 clusters, ~4500 multiple images; median theta_E ~ 30" (z_s = 9); Einstein radii "fully compatible" with CDM. | Models likely released (not checked) | 14-16 at most; NOT 20 | NONE for row 20: cluster cores at tens to hundreds of kpc are at g >> a0. |
| 2611.12845 Zhang+8 | 11-09 | XRISM: AGN-driven core turbulence in A1795; merger-driven in A2029. | XRISM archive | 14-16 (hydrostatic bias in cores) | NONE for row 20; core-only. |
| 2611.06304 Euclid (Fumagalli+140) | 11-04 | Survey mask effects on cluster 2PCF for DR1 (mocks). | None | none | NONE. |

**Row 20 (outer cluster shear, FAILS):** nothing in the window can break it further or rescue it.

## Topic 3: rotation curves, RAR, BTFR

| arXiv | Date | Content | Public data | Row | Power vs Newton / LCDM |
|---|---|---|---|---|---|
| **2611.15528 Yuan+7** | 11-11 | UGCA 320 (gas-rich dwarf, D = 6.03 Mpc TRGB; log M* = 8.31, log M_HI = 8.96; R_e = 2.02 kpc). MUSE H-alpha inner + MeerKAT MHONGOOSE HI to ~9.4 kpc (high-res) / ~11.4 kpc (low-res). NFW fails (chi2_nu ~ 20); cored ISO r_c = 7.62 +- 0.80 kpc (~4 R_e), V_inf 117 km/s; gNFW gamma = 0.36 +- 0.12. Systematics (i = 70 / 78 deg, PA, Upsilon*, disc thickness) keep r_c large. No MOND / RAR discussion. | MHONGOOSE cubes public (mhongoose.astron.nl, target J1303-17b) except the highest-res cube; MUSE on request. Curve NOT tabulated (Fig. 9 only); Table 5 gives halo fits. | 1 (SPARC-class RC test, out of sample), 3 (shape of what is not baryons) | **HIGH vs Newton**: SI check here, M_b = 1.42e9 Msun (1.33 x HI), g_N(10 kpc) = 0.021 a0 and v_N = 25 km/s, while the ISO fit implies ~ 65-70 km/s at 9-11 kpc. **Moderate vs LCDM**: the law has zero halo parameters; a core extending to 4 R_e is a known LCDM-feedback problem. Illustrative deep-limit v_flat = 64.8 / 67.9 km/s (canonical / alt), but HI mass extends past the last point, so the law's curve there sits below that; a FAIL LOW is possible. Inclination (70-78 deg) moves V_inf by +-20 %. |
| 2611.07064 Gomez-Espinoza+29 (ALPINE-CRISTAL-JWST) | 11-04 | NIRSpec IFU stellar / baryonic TFR at z = 4-6: 5 discs of 18 (M* 1e9.5-1e10.5, v_rot 91-127, sigma 66-129 km/s). BTFR zero point -0.57 +- 0.20 dex vs local, -0.30 vs z ~ 2.3 (slope fixed). | Not checked | 26 (a0(z)), 7 / 8 | Probably **NO POWER**: g at 1-3 kpc for v = 110 km/s is 4.2-1.4 a0 (SI here), and sigma ~ v (pressure support, asymmetric-drift-dependent). The offset runs in the direction an a0 ~ H(z) model also predicts, so it is the same pressure as MDZ1 on row 26, but a flat-a0 law can absorb it through compact Newtonian discs. Do not count it against the law without radii and g_bar per disc. |
| 2611.07332 Wozniak+3 | 11-05 | NGC 5055: toroidal field ~5-12 microG needed to make up the outer-disc rotation excess vs a modelled reference. | SPARC galaxy | none | NONE (the reference curve is modelled, not measured). |
| 2611.17835 Miyazaki+2 | 11-13 | Schwarzschild models of Sculptor, Draco, UMi: M_h and slope at r_h robust to priors; consistent with FIRE-2 LCDM. | Uses public velocities | 37 | LOW; DSB1 already graded this class (NO POWER). |
| 2611.06966 Mirabile+9 | 11-04 | ELT NEXUS forecast for UDG globular-cluster kinematics to 60-70 Mpc. | Forecast | 36 / 37 family | NONE now. |

No new MaNGA, WALLABY, DESI Tully-Fisher or SPARC-like RAR sample in the window. **Row 36 (DF2 / DF4 / NGC 147 /
IC 1613, FAILS):** no new kinematics of any of the four (NGC 185 2611.06547 is stellar populations only). Nothing can
break row 36 further this window.

## Topic 4: Milky Way halo mass / circular velocity

| arXiv | Date | Content | Public data | Row | Power |
|---|---|---|---|---|---|
| 2611.21042 Zavada+1 | 11-16 | 27.5 M Gaia DR3 stars with 3D velocities: V_c(R0) = 234 +- 4 km/s, V_c(R) for 3-14 kpc, R-Z velocity maps. | Gaia DR3 | 32 | LOW: inner disc, where the law needs the stellar mass (row 32 already EQUALS THE LAW). |
| 2611.13837 Guo+4 | 11-10 | Galactic potential from phase-snail shapes (8 <= R_g <= 11 kpc): M200 = 0.81 (+0.22 / -0.23) e12; local DM density 0.0076-0.0097 Msun/pc^3; snails alone give a flatter curve than observed. | Gaia DR3 | 32 (vertical force) | LOW and not framework-native: the output is a Newtonian halo fit. A vertical-force-at-z test is in principle a MOND phantom-disc probe, but only if refit with the law's potential. |
| 2611.15301 Cavieres+7 | 11-11 | Five new Magellanic Stream stellar candidates at 58-95 kpc, a broad debris field closer than models. | Catalogue (87,763 K-giant candidates) | 27 / 28, 30 | Contamination flag for outer halo bins (like LIT2's Zinn OVO). No power. |
| 2611.10127 Weisz+5 (Euclid Q1) | 11-06 | Resolved Euclid photometry of AM-1 (D ~ 120 kpc, M* ~ 2e4 Msun, r_h 12-16 pc); DOLPHOT Euclid module released. | DOLPHOT v2.1 + PSFs public | none yet | Photometry only. AM-1 is an EFE-dominated outer globular (SI here: internal g ~ 0.13 a0 vs MW field ~ 0.6 a0 at 120 kpc); a velocity dispersion would be a Pal 14-class test. No kinematics; no lane. |

MW mass papers already in LIT1 / LIT2 (2611.05518-21, 2611.15560, 2611.21732) are not repeated; MWQ1 already graded
2611.21732 today.

## DESI / Euclid papers in the window missed by LIT1 and LIT2

| arXiv | Date | Content | Public data | Row | Power |
|---|---|---|---|---|---|
| 2611.07524 Shen Li+2 | 11-05 | HSC lens candidates confirmed with DESI spectroscopy, II: 80 systems at z_lens > 0.8 modelled; 71 secure. | Paper tables | 39 / 40 | NO POWER vs Newton (inside theta_E at many a0, as for ECLIPSE); total mass only. |
| 2611.06667 Euclid Q1 Space Warps | 11-04 | Citizen grading; expects ~12,500 true lenses in DR1. | Q1 | 39 / 40 selection | none |
| 2611.12734 Chen+12 | 11-09 | DESI galaxy-quasar pairs: Mg II CGM equivalent width tracks the SHMR. | DESI DR1 | none (33 at most) | NONE: CGM absorption, not mass. |
| 2611.12860 CHIME/FRB | 11-09 | FRB DM excess 119 +- 44 pc/cm^3 within R_vir of nearby halos; n_e ~ r^(-3 beta), beta = 0.68. | CHIME catalogue | 33 (hot gas) | NONE: adds baryons; row 33 already finds hot gas does not supply the curve. |
| 2611.15884 Romano+6 | 11-11 | DESI DR1 ionised outflows in ~5800 dwarfs. | DESI DR1 | none | none |
| 2611.14639 Singh+64 | 11-10 | DESI R(V) extinction variations at high latitude. | DESI | none (photometric systematics) | none |
| 2611.21721 Hotinli+3 | 11-16 | kSZ velocity reconstruction, SPT-3G x DESI-LS LRGs. | maps | none | none |
| 2611.10084, 2611.09743 | 11-06 | DESI BGS summary-statistics forecast; oscillating-DE fit to DESI BAO. | none | 26 context | none |

## Ranked new lanes (at most 5; none launched)

1. **UGCA 320 sealed law curve, then grade (rows 1 / 3).** Seal the law's v(R) on both footings from baryons only
   (Sersic n = 0.62, R_e = 2.02 kpc, log M* = 8.31; HI surface density from the public MHONGOOSE moment-0 of
   J1303-17b, x 1.33; D = 6.03 Mpc), with an external-field bracket for the galaxy's group environment, BEFORE
   digitising Fig. 9. Then grade at the paper's radii over the inclination bracket 70-78 deg. Real power against
   Newton (g_N ~ 0.02 a0 at 10 kpc) and a zero-parameter test where LCDM needs a 7.6 kpc core. Honest risks: not blind
   (the figure is public), the curve must be digitised, and the law may FAIL LOW at the last point. Cheap.
2. **ALPINE-CRISTAL z = 4-6 BTFR (row 26).** Pull the five discs' radii, v_rot, sigma, M*, M_gas; compute g_bar at the
   measurement radius and the law's (flat a0) prediction with an asymmetric-drift bracket. Expected verdict NO POWER
   (g ~ 1.4-4 a0, sigma ~ v); its value is to record whether the -0.57 dex offset adds to MDZ1's pressure on row 26 or
   is absorbed by compactness. Cheap; do not grade until per-disc radii are in hand.
3. **Outer-halo contamination mask update (rows 27 / 28 / 30), bookkeeping only.** Add Cavieres' Magellanic debris
   (58-95 kpc) beside Zinn's OVO (LIT2) to the RRL / BHB masks; re-run nothing until a bin actually holds those stars.
   NO POWER by itself.
4. **Post-DR4 wide-binary systematics note (row 38), after 12-02 only.** Nagpal's tide-thermalised eccentricities and
   Chulkov's multipeak-fraction companion flag as robustness checks to run alongside (never inside) the frozen DR4
   scoring. Do not edit the pre-registration.
5. **Do not launch:** HSC-DESI z > 0.8 lenses (NO POWER, many a0), VENUS cluster cores (NO POWER for row 20), phase
   snails / Zavada inner curve (Newtonian-halo outputs, row 32 already EQUALS THE LAW), AM-1 (no kinematics).

**Rows 20 and 36:** no paper in the window can break either wall further; no outer cluster shear, splashback, DF2 /
DF4, NGC 147 or IC 1613 kinematics appeared. Lane 1 is the only item with power, and its failure mode would touch the
rotation-curve rows (1 / 3), not 20 or 36.
