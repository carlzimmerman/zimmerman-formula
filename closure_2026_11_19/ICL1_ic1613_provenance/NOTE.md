# ICL1 NOTE: provenance of every IC 1613 input behind row 36 (LGJ1 / RB36 / RT36)

2026-11-19. Literature and provenance lane: no fit, no new graded number, no scorecard word. Adopts nothing. kappa = 1/2
FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle. Form B: no external field.
Not committed (lane rules). On-disk sources were read in full where cited (Taibi 2024 TeX, Oh 2015 TeX and its IC 1613
figure, LGJ1 / RB36 / RT36 / FN4a files). Web look-ups are marked (W) and are PROVISIONAL (summariser reads of abstract
or ar5iv pages; numbers to be re-read from the journal tables before any deposit).

## Bottom line

1. **The stellar residual is held up by the data side, not the model side.** Two independent instruments, fields and
   samples agree on the dispersion: Keck/DEIMOS (Kirby 2014, 139 RGB, one mask on the optical minor axis) sigma
   10.8 +1.0 -0.9; VLT/MUSE (Taibi 2024, 746 stars, 3 fields on the western semi-major axis) 11.2 +- 0.4. The MUSE errors
   pass mock tests (scaled residual SD 0.9-1.0 for red giants). Unresolved binaries can only lower sigma (10-20 %
   inflation expected for RGB), which deepens the fail. Form B needs about 18-20 km/s. No velocity-side correction
   comes within 0.2 dex.
2. **The stars give an inclination-free mass that already vetoes the gas inclination rescue.** M_1/2 = 1.0-1.1e8 Msun
   (Kirby 2014; Taibi 2024 Wolf estimator), i.e. V_c(r_1/2) about 15-19 km/s (Kirby-based 18.7 +1.7 -1.6 at 1.4 kpc,
   quoted by Oman 2016; MUSE 15 +- 2 at 2.0 kpc). The HI curve agrees with this at i ~ 32-48 deg. LGJ1 needs i = 18 deg
   for the gas, which would put the gas V_c near 40 km/s, twice the stars' inclination-free value. Under Newton the two
   tracers agree; under form B both fall far low. A low inclination cannot fix both.
3. **A provenance flag on the gas curve (it cannot help the law; it can only hurt).** Oh 2015's Table 1 gives IC 1613
   i = 48.0 +- 0.0 ("average kinematic inclination"). Oh's own Fig. A.56 (on disk, INCL panel, checked by rendering the
   PDF) draws the adopted line at about 35 deg, with ring values scattered from 10 to 80 deg. Oman et al. 2016 (W) make
   the same remark ("probably a compromise choice"). LGJ1 and RB36 rescale the VizieR curve as if it were at i 48. Against
   that, FN4a's own ring fit to the cube at Oh's i 48 geometry gives 16.10 km/s at R_max, matching Oh's uncorrected
   amplitude. So the curve's true reference inclination is unresolved. If it is 35 deg, every LGJ1 gas reading is
   0.225 dex deeper (primary -0.99 at i 48; -0.85 at Read's 39.4), and the inclination the law needs falls to 13.8 deg.
4. **Agreed inputs.** The gas mass and distance are well settled. The stellar mass is the loosest baryon input: the
   published values span 0.8 dex, and LGJ1 sits in the upper half of that range.

## Source table

| # | source | what it gives for IC 1613 | used by | status |
|---|---|---|---|---|
| K1 | Kirby et al. 2014 (arXiv 1401.1208) (W) | 199 targets on one DEIMOS mask "i1613a" (10.3 h), **139 RGB members**, sigma **10.8 +1.0 -0.9**, v_sys -231.6 +- 1.2, 2.1 km/s systematic floor, no rotation fitted; r_h 1040 +- 65 pc; D 758 +- 4 (Bernard 2010); L_V 100 +20 -10 e6 (RC3); **M_1/2 1.1 +- 0.2 e8**, (M/L_V)_1/2 2.2 +- 0.5; no MOND, no per-galaxy halo fit | RB36 KA3 | mask lies along the optical minor axis (Taibi 2024), so rotation is unconstrained |
| K2 | Wheeler et al. 2017 (arXiv 1511.01095) | reanalysis of K1: v_rot 4.99 +3.96 -6.57 (barely detected); sigma_tot 11.02 | RB36 | on disk (`RB36/inputs/wheeler2017_table1.csv`) |
| K3 | **Taibi et al. 2024, A&A, "From gas to stars: MUSEings on the internal evolution of IC 1613" (arXiv 2402.01631)**, ESO prog. 097.B-0373 | 3 MUSE WFM fields (~1'x1', 4x2770 s each) "approximately along the projected semi-major axis, West side", **chosen to avoid star-forming regions**; F1/F2/F3 at x' 0.36 / 2.91 / 5.76 arcmin = **0.05 / 0.38 / 0.76 R_h(major 7.6')**; 746 members (P>0.95) of 751; **615 RGS (RGB+AGB, Teff <= 7500 K, ages > 1-1.5 Gyr), 131 MS (35-560 Myr, incl. 24 Be)**, 14 C stars; median delta_v 6.5 km/s (RGS errors pass mock tests; MS errors underestimated at S/N_550 < 10, cut at 25 km/s); global sigma 11.2 +- 0.4, gradient k 1.1 +- 0.3 km/s/arcmin on the HI PA (ln B 4.5); **per field sigma 12.1 / 9.0 / 8.2 (N 410 / 274 / 62); RGS only 12.2 / 9.3 / 8.6**; MS 11.8 / 6.2 / 5.2; field means -231.3 / -236.2 / -234.5; binaries NOT checked (RGB inflation 10-20 % expected; MS/OB high multiplicity); F1 sits in the central HI hole beside a SN-remnant-like ionised shell; stellar-only inclination **36 +- 11 (Read formalism) / 32 +- 11 (Weijmans)**; v_circ(r_1/2) 15 +- 2, M_dyn(2.0 kpc) 1.1 +- 0.3 e8, Wolf 1.0 +- 0.2 e8; v/sigma(R_e) ~0.5 for evolved stars | LGJ1 (Tables 3-4 + log) | on disk (`_external_data/ic1613_muse2024/src/`); per-star catalogue not public (FN4 READINESS) |
| G1 | Lake & Skillman 1989 (via K3, W) | low-res HI: i = 38 +- 5, V_max ~25, single-dish M_HI ~6e7; argues against face-on (HI outer isophotes match the stellar shape and the kinematic PA) | none | not read directly |
| G2 | Silich et al. 2006 (astro-ph/0510812) (W) | VLA: 482 Jy km/s -> **M_HI 6.0e7 at 725 kpc**; HI 1D sigma 5.9 km/s; main supershell ~1 kpc across, 2.8e7 Msun HI, no regular expansion (pressure-confined); smaller shells expand 12-18 km/s; ionised shells up to 60-75 km/s; "almost linear" rotation curve inside 2.5 kpc | none | |
| G3 | **Oh et al. 2015 (arXiv 1502.01281; VizieR J/AJ/149/180)** | LITTLE THINGS bulk-velocity tilted rings: D 0.7 Mpc (Hunter 2012), PA 73.7, **i 48.0 +- 0.0 in Table 1 but adopted line ~35 deg in Fig. A.56**, R_max 2.71 kpc, V(R_max) 16.9, Viso 21.1, **M_gas 5.93e7, M*_KIN 1.94e7, M*_SED 2.88e7 (Zhang 2012)**, M_V -14.6 | LGJ1 gas curve; RB36 | on disk; see bottom-line point 3 |
| G4 | Hunter et al. 2012 / LITTLE THINGS maps | NA moment-0 263 Jy km/s -> **M_HI 3.0e7 at 0.7 Mpc** (interferometer only; misses flux); R_d 0.58 +- 0.02 kpc; V-band shape i 37.9 (Oman 2016) | LGJ1 bracket; FN4a | on disk |
| G5 | **LGLBS, Koch et al. 2025 (arXiv 2506.11792)** + atlas 2607.21841 (W) | all four VLA configurations + GBT, <5" (10-20 pc), 0.4 km/s channels; IC 1613 **M_HI (6.3 +- 0.1)e7**, 59 % above LITTLE THINGS (short spacings); **HI v1.0 products public (CANFAR)** | none | the best HI data now available; not yet used in this repo |
| G6 | Read et al. 2016 (arXiv 1601.05821) (W) | D 740 +- 10 (Scowcroft 2013); **M* 1.5 +- 0.5 e7** (cites Zhang 2012 / Oh 2015), M_gas 8e7, R* 0.65, R_gas 1.29 kpc; 3DBarolo **i 39.4 +- 2.3**, mocks show bias to ~40 deg when i_true ~15; coreNFW fit poor (M200 4.7e8 at 39.4; 7.75e9 at 15); "not well-suited for testing LCDM" | RB36 / LGJ1 (i 39) | M* is half of G3's SED value for the same cited source: unresolved |
| G7 | Collins & Read 2022 (via K3) | i ~20 deg would put IC 1613 on the BTFR | none | |
| L1 | Oman et al. 2016, "Missing dark matter in dwarf galaxies?" (arXiv 1601.01026) (W) | M* 2.88e7, M_bar 8.77e7, V 19.3-21.1; one of two "genuinely puzzling" BTF outliers vs APOSTLE; needs i ~20 (V 20 -> 30); distance not a fix (Cepheid 0.77 +- 0.04, TRGB 0.71 +- 0.06 Mpc); inner deficit ~2x at 1 kpc | none | |
| L2 | Iorio et al. 2017; Read et al. 2017 (via Mancera Pina 2020, arXiv 2004.14392) (W) | **IC 1613 excluded** from the 3DBarolo sample and the SMHM mass models: uncertain inclination and equilibrium | none | the exclusion reason is second-hand |
| L3 | Beck 2026 "For modified gravity, it's the LITTLE THINGS that matter" (arXiv 2605.27217) (W) | MOND vs cored halos on 18 LITTLE THINGS + 19 SPARC; **IC 1613 excluded** ("due to the presence of a bar") | none | reason not corroborated elsewhere |
| D1 | Bernard et al. 2010 (via K3) | compilation (m-M)_0 24.400 +- 0.014 (759 +- 5 kpc) | LGJ1 bracket | |
| D2 | Hatt et al. 2017, CCHP II (arXiv 1703.06468) (W) | TRGB 24.30 +- 0.03 +- 0.05 (724 kpc); RR Lyrae 24.28; Madore 2018 NIR TRGB 24.32 +- 0.02 +- 0.06 | | |
| D3 | Pietrzynski 2006 (NIR Cepheids); Scowcroft 2013 (Spitzer Cepheids, 740 +- 10 per G6) | ~24.29 (memory, PROVISIONAL) | | |
| S1 | McConnachie 2012 | M_V -15.2, L_V ~1e8, M* ~1e8 (M/L 1) | K3 Table 1 | |
| S2 | Higgs et al. 2021 (via K3) | R_e 6.8 +- 0.05' circularised (1.50 kpc at 759), PA 90 +- 1, eps 0.20 +- 0.05 | LGJ1 (7.57' major) | |
| S3 | Skillman 2014; Weisz 2014 SFH; LGJ1/CFG827 SSP | near-constant SFH, [Fe/H] -2.0 -> -0.8; **Upsilon_V 0.657 (0.613-0.821)** | LGJ1, RB36 | the ACS field lies near R_h; whole-galaxy normalisation not checked |
| S4 | Pucha et al. 2019 (HSC) (via K3) | RGB, HB and young MS all extend to ~24' (~4 R_e) | none | |
| M1 | MOND / RAR literature (W) | **no dedicated MOND, RAR or BTFR-in-MOND treatment of IC 1613 was found**: not in SPARC, not among Lelli 2017's dSphs, not in McGaugh & Wolf 2010 (dSph only), excluded from Beck 2026. In LCDM work it is flagged only as a BTF outlier (L1, G6, G7, K3: "will confirm IC 1613 as an outlier of the BTFR" if i ~35) | | Famaey & McGaugh 2012 not checked |

Not located in this pass: a Tolstoy stellar-spectroscopy paper on IC 1613 kinematics; the Oman et al. 2015 "diversity" use of
IC 1613 (only Oman 2016 was read); Zhang 2012's own table.

## Agreed numbers with ranges (what a re-grade should carry)

| input | agreed value | published range | LGJ1 used | strength |
|---|---|---|---|---|
| distance | 731-759 kpc | 718-760 (m-M 24.28-24.40) | 731.14 (+-14; 759 bracket -0.017 dex) | strong |
| stellar sigma (global) | 10.8-11.2 km/s | 10.8 +1.0 -0.9 (Keck) / 11.2 +- 0.4 (MUSE) | MUSE per field | **strong** (two instruments) |
| stellar sigma profile | falling, 12 -> 9 -> 8 km/s to 0.76 R_h | RGS-only 12.2 / 9.3 / 8.6 | yes | moderate (F3: 62 stars; nothing beyond 0.76 R_h; F1 in the HI hole) |
| M_1/2 (inclination-free) | 1.0-1.1e8 Msun | +-0.2-0.3e8 | implied | strong |
| M_HI | 6.0-6.3e7 (x 1.33 -> M_gas 8.0-8.4e7) | 3.0e7 (LT map) to 6.3e7 (LGLBS) | 8.1e7 total gas | **strong** (single-dish, Silich VLA, LGLBS agree) |
| L_V | ~1e8 Lsun | M_V -14.6 to -15.2 (0.24 dex) | M_V -15.12 | moderate |
| M* | none agreed | **1.5e7 (Read 2016) - 1.9e7 (Oh KIN) - 2.9e7 (Zhang SED) - 6.3e7 (SFH Upsilon 0.66) - 1e8 (M/L 1)** | 6.3e7 | **weak (0.8 dex)** |
| R_e | 1.4-1.6 kpc | 0.97 kpc (Hunter R_d, Oman) to 1.61 kpc (major); Kirby 1.04 kpc | 7.57' major | moderate (Hunter bracket +0.06) |
| HI inclination | 32-40 deg | 15 (Read mock bias) / ~20 (BTF) / 32 +- 11, 36 +- 11 (stars) / 37-38 (optical, LS89) / 39.4 +- 2.3 / 48 (Oh table) / 53.5 (FN4a free cube fit) | 48 | **weakest gas input** |
| Oh curve reference i | 48 or 35 | see bottom line 3 | 48 | **unresolved** |
| equilibrium | doubtful | 1 kpc supershell, central hole, shells 12-25 km/s | assumed | weak (cannot be quantified from data now) |

## Weakest inputs, in order

1. HI inclination, together with the reference inclination of Oh's tabulated curve. These touch the gas row only.
2. Stellar mass normalisation (0.8 dex spread). This touches both rows, and the stars more.
3. Equilibrium: holes, shells, and F1 sitting in the central cavity. It explains the profile-shape fail (p 3e-4), but
   LGJ1 already shows that dropping F1 deepens the level (-0.60).
4. Size (R_e 0.97-1.61 kpc), at about 0.06 dex.

Distance (0.02 dex), velocity errors (<0.05 dex) and binaries (can only deepen the fail) are not levers.

## Ranked data-side questions that could move the residual by >= 0.2 dex (at most 3)

1. **What is IC 1613's HI inclination, and at what inclination is Oh's tabulated curve?** Gas row only. The public LGLBS cube
   (<5", 0.4 km/s, GBT-combined) supports a 3D tilted-ring fit, and a joint stars-plus-gas fit (WLM-style, Leung 2021)
   would use the MUSE asymmetric drift as an inclination-free anchor. Reach, with LGJ1's gas reading taken on a 48 deg
   reference: i 39.4 -> -0.63, i 32 -> -0.47, i 20 -> -0.09. On a 35 deg reference: i 48 -> -0.99, i 39.4 -> -0.85.
   Prior: low for a rescue. Every geometric and stellar measure lies between 32 and 54 deg, and the stars' M_1/2 caps any
   lift at the stellar row's level (about -0.5). It cannot move the stellar row.
2. **What is the total stellar mass (and L_V)?** Both rows, the stars more. LGJ1's 6.3e7 is in the upper half of a 0.8 dex
   spread. RB36 measured +0.08 dex at Zhang's SED mass, and about +0.14 at Oh's 1.9e7 (R+2s +0.004). The lowest corner
   (Read's 1.5e7 with M_V -14.6) might reach about +0.2. That figure is a hand estimate from the M_enc^(1/2) scaling, not
   run. Data: a whole-galaxy resolved-star mass (HSC star counts of Pucha 2019 normalised by the Skillman / Weisz SFH), or
   NIR / 3.6 um photometry with a stated Upsilon. The open question is also why Read 2016 and Oh 2015 give different
   masses (1.5e7 vs 2.9e7) from the same cited source. Even at the low corner, the stellar row stays near -0.3 (still low).
3. **Does the stellar dispersion keep falling beyond 0.76 R_h, and off the major axis?** Stellar row only. Form B predicts a
   flat-to-rising 18-20 km/s. The F3 bin (62 stars, 8.2 +1.2 -1.0) is the only point past 0.4 R_h. Data: release of the
   MUSE per-star catalogue (not public), Kirby's per-star velocities split by radius (minor axis, wider area), or new
   wide-field spectra (DESI / WEAVE / 4MOST-class). Reaching 0.2 dex would need sigma of about 13-14 km/s over the outer
   half of the light. Kirby's global 10.8 over a wider footprint already argues against it, so the prior is low. It is the
   only stellar-side kinematic route that could reach 0.2 dex.

No single data-side question in hand is likely to take IC 1613's stellar row out of LOW. The gas row can rise only toward
the stellar row's level.

## Files

`NOTE.md` (this file). Scratch: Oh 2015 Fig. A.56 was rendered from the on-disk e-print to check the INCL panel; nothing
else was written. Nothing downloaded.

kappa = 1/2 FITTED; not theory closed. Relabels nothing.
