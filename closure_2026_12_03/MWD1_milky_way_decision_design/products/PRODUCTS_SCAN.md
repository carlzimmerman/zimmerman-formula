# PROVISIONAL web scan (MWD1 products), 2026-12-02/03, design facts only, no verdict weight

**PROVISIONAL.** Every fact below was read from a web page through an automated reader that paraphrases the page
with a small model. Numbers marked "read" came back from the named primary page; quote marks mean the reader said the
text was verbatim, and none has been checked by eye. "Estimate" means arithmetic done in this scan, not a published
figure. No archive query, no data file, no login, no PDF saved. Nothing here is scored or compared with any
prediction. Not committed.

Already covered in `closure_2026_12_02/DR4LIT1_release_literature_scan/SCAN.md` and not repeated here: the DR4 table
list and NSS tables, the 35 known issues, the RUWE / `ipd_frac_multi_peak` / `spurious_class` / `unreliable_astrometry`
notes, the `all_source_rvs` error calibration (0.112 km/s floor in quadrature, factor 1.0 for G_RVS <= 11, 1.3 for
11-14, polynomial fainter), `dr3_neighbourhood` matching, and the empty DR4 rotation-curve search of 2026-12-02.

---

## 1. What DR4 publishes (data model)

| item | answer | source |
|---|---|---|
| Astrophysical parameters | **Published now, not deferred.** `ap_xp` 999,939,280 rows (GSP-Phot, ESP-UCD, FLAME from BP/RP); `ap_xp_supp` 998,978,501; `ap_rvs` 35,825,564 (GSP-Spec + RVS-based FLAME); `ap_chem` 35,825,564; `ap_class` 1.79 B; `ap_hot`, `ap_emission`; `mcmc_samples_gsp_phot` 998,981,564. Only three PV tables are "Expected in 2027" (cluster members / means, photometry time delays). | https://www.cosmos.esa.int/web/gaia/dr4 (read) |
| AP columns inside `gaia_source` | `distance_gspphot` ("Distance (assuming source is a single star) inferred by GSP-Phot Aeneas from BP/RP spectra"), `teff`, `logg`, `mh`, `ag`, `ebpminrp`, `ap_origin` (vari_rrlyrae / ap_hot / ap_rvs = GSP-Spec / ap_xp = GSP-Phot or ESP-UCD / ap_emission). No FLAME distance seen in `gaia_source`. | https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html (read in two parts) |
| `ap_xp` distances | `distance_gspphot` with 16th / 84th percentiles; fit in log10 d with a prior on [0, 5] (1 pc to 100 kpc). The page says the table carries known issues. **No statement found on GSP-Phot distance quality for distant giants** (DR3's GSP-Phot distances had known problems for distant stars; from memory, not verified here). | https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrophysical_parameters/ssec_dm_ap_xp.html (read, first 100k of 118k chars) |
| BP/RP (XP) spectra | **Published now**: `xp_continuous_mean_spectrum` 1,824,229,813 sources (22 TB, DataLink), `xp_summary` (55 GB), `xp_epoch_spectrum` (119 TB, epoch). RVS: `rvs_mean_spectrum` 250,022,127 (1.8 TB). | DR4 content page (read); sizes from the counts table (section 2) |
| Valid RVs in `gaia_source` | **84,672,577** after post-processing (Bright 37,971,446; Faint 46,701,131); 96.2 % have `rv_template_teff` in (3500, 6500] K. `all_source_rvs` holds 312,247,580 rows (valid and invalid). Valid `grvs_mag` 130,282,133. DR3 had 33,812,183 RVs. | https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu6spe/sec_cu6spe_qa/ssec_cu6spe_postproc.html (read); DR3: https://arxiv.org/abs/2206.05902 |
| RV faint limit and rules | RVs invalidated for `external_apparent_grvs` > 16; epoch RVs only to G_RVS <= 14; `rv_template_teff` > 8500 K invalidated; extra outlier cut for G_RVS > 14 (`rv_outlier_probability` > 1 - 0.5 (G_RVS - 14)); |RV| or error > 1000 km/s invalidated; SB2 with `fraction_double_lined` >= 0.1 invalidated. | same page; gaia_source page |
| RV precision for giants at G_RVS 11-14 | **No DR4 number in text form.** The QA page plots median `radial_velocity_single_error` vs G_RVS by template temperature (Fig. 6.24) without quoting values; the "Properties and validation of the radial velocities" paper is "Expected 2027". DR3 reference: median formal precision 1.3 km/s at G_RVS = 12 and 6.4 km/s at G_RVS = 14 (Katz et al. 2023). Estimate (not published): DR4's 66 vs 34 months of data suggest roughly x0.7 on the random part, i.e. about 1 km/s at 12 and 4-5 km/s at 14, several km/s at 15-16. | QA page above; https://arxiv.org/abs/2206.05902; https://www.cosmos.esa.int/web/gaia/dr4-papers (read) |
| Astrometric precision vs G (DR4, six-parameter solutions, median, J2017.5) | parallax **0.0188 / 0.0503 / 0.372 mas** at G = 15 / 17 / 20; pmra **0.0101 / 0.0268 / 0.216 mas/yr**; pmdec **0.0085 / 0.0228 / 0.176 mas/yr** (Table 4.7). 1,835 M six-parameter and 147 M two-parameter solutions. | https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/ (read) |
| Same, DR3 | parallax 0.02-0.03 / 0.07 / 0.5 / 1.3 mas at G < 15 / 17 / 20 / 21; proper motion 0.02-0.03 / 0.07 / 0.5 / 1.4 mas/yr. So DR4 is about x0.7 in parallax and about x0.35-0.4 in proper motion. | https://www.cosmos.esa.int/web/gaia/earlydr3 (read) |
| Formal vs true errors | Formal uncertainties "are generally underestimated by a moderate factor, usually in the range 1.05 to 1.3"; no general prescription. | https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/sec_cu3ast_form.html (read) |
| Parallax zero point | Median quasar parallax **-46 µas** (DR3 -20, DR2 -28). `tentative_parallax_bias` = Z(G*, nu_eff, alpha, delta) from Lindegren et al. (2026), covering scales of about 30 deg and larger; "to be subtracted from parallax"; on average 20-30 µas more negative than the DR3 recipe; much weaker colour dependence, especially G* < 13. Residual RMS (quasars): parallax 7.1 / 7.7 / 8.0 µas at > 10 / > 5 / > 1 deg (DR3 7.7 / 8.7 / 11.6); proper motion 3.2 / 3.5 / 4.1 µas/yr per component (DR3 8.0 / 9.9 / 13.4). Validity range in G and colour, and residual after correction: **not stated on the pages read** (in the Lindegren et al. 2026 paper, not read). Linked known issue "LargeNegativeParallaxes" (some quasar / galaxy subsets biased by -100 µas or more, cause unknown). | https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/sec_cu3ast_syst.html (read); gaia_source page; DR4LIT1 SCAN 1A |
| Pre-release performance model (for comparison) | ESA's model gave DR4 parallax 22 / 59 / 462 µas at G = 15 / 17 / 20 and sigma_mu = 0.54 sigma_parallax; RV model valid to G_RVS <= 16 (12 for hot stars). The achieved Table 4.7 values are about 15 % better. | https://www.cosmos.esa.int/web/gaia/science-performance (read) |

Design arithmetic (estimate): at G = 17 a 0.027 mas/yr proper-motion error is 2.6 km/s per component at 20 kpc
(0.95 km/s at G = 15). Parallax at G = 17 (0.050 mas) is larger than the parallax of a star at 20 kpc (0.050 mas), so
beyond about 5-8 kpc heliocentric the distances must be spectrophotometric. A luminous giant (M_G about -1.5, A_G
about 0.5) at the RV limit (G about 17 for G_RVS = 16, using G - G_RVS about 1 for K giants, assumed) sits at about
40 kpc heliocentric, so DR4 RVs in principle reach the anticentre disc past R = 27 kpc.

## 2. Bulk download sizes

| table | rows | size (Apache Parquet, SI) |
|---|---|---|
| `gaia_source` | 2,000,033,276 | **586 GB** |
| `all_source_astrometry` | 2,793,009,568 | 610 GB |
| `all_source_photometry` | 2,793,009,568 | 755 GB |
| `all_source_rvs` | 312,247,580 | **28 GB** |
| `all_source_flags` | 2,793,009,568 | 44 GB |
| `ap_xp` | 999,939,280 | 298 GB |
| `ap_rvs` | 35,825,564 | 9.8 GB |
| `ap_chem` | 35,825,564 | 1.6 GB |
| `xp_summary` | 1,824,229,813 | 55 GB |
| `xp_continuous_mean_spectrum` | 1,824,229,813 | 22 TB |
| `rvs_mean_spectrum` | 250,022,127 | 1.8 TB |
| `mcmc_samples_gsp_phot` | 998,981,564 | 9.3 TB |
| `dr3_neighbourhood` | 2,448,832,159 | 29 GB |
| `vari_cepheid` / `vari_rrlyrae` | 19,339 / 246,380 | 128 MB / 205 MB |

Source: Table 18.19, https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9cva/sec_cu9cva_ingestion/ssec_cu9cva_ingestion_counts.html
(read; sizes are Parquet files, checksums excluded). Whole release "of the order of about 400 TB" (DR4 content page).

- **Layout:** Archive release notes v4.0 (2026-12-02): "all VOParquet files with Gaia DR4 data have been added", with
  "hierarchical partitioning of 1788 HEALPix tiles ('regions')". HEALPix level and file count per table not stated
  (so `gaia_source` is about 1,788 files of about 330 MB each on average, estimate). The CDN browser
  (https://cdn.gea.esac.esa.int/Gaia/gdr4/) is a JavaScript page and returned no listing to the reader. DR3 used
  gzip ECSV in 3,386 HEALPix-8 ranges; DR4 changed format. https://www.cosmos.esa.int/web/gaia-users/archive/release-notes (read)
- **Column subsets:** **bulk files are whole tables per tile; no column-subset bulk product was found.** Parquet is
  columnar, so a client that does HTTP range reads could fetch only some columns, but whether the CDN serves byte
  ranges was not verified. Estimate for a disc-kinematics column set (source_id, ra, dec, parallax + error, pmra, pmdec
  + errors, the three parallax/pm correlations, radial_velocity + error, G / BP / RP, ruwe, tentative_parallax_bias):
  about 100 bytes per row uncompressed, about 140-180 GB for all 2.0 B rows, about 8-10 GB for the 84.7 M rows with a
  valid RV.
- **TAP route for the RV subset:** the anonymous output cap is 3,000,000 rows per job and the asynchronous timeout 90
  minutes (registered: no row cap, 120 minutes, quota 2 GB in one page, 20 GB in the old FAQ; DR4 changed anonymous
  privileges, details in a FAQ not read). The 84.7 M-row RV subset therefore needs a login or about 30 chunked jobs
  (estimate). https://www.cosmos.esa.int/web/gaia-users/archive/extract-data (read); FAQ-old snippet (unverified)

## 3. The Ou+24 and Eilers+19 systematic budgets

**Ou, Eilers, Necib & Frebel 2024** (arXiv:2303.12838, MNRAS 528, 693). https://arxiv.org/html/2303.12838v2 (read, 100k of
102k chars). Sample: 120,309 APOGEE DR17 RGB (log g 0-2.2) x Gaia DR3 x WISE x 2MASS; disc sample 33,335 ([alpha/Fe] < 0.12,
|v_z| < 100 km/s, |z| < 1 kpc or within 6 deg, 60 deg wedge, R > 6 kpc); 37 bins R = 6.27-27.31 kpc. Spectrophotometric
parallaxes: median 8 % (Gaia 14 % on the same stars); constant 17 µas zero-point offset applied to DR3 parallaxes;
two-fold cross-training (A trains B and B trains A), lambda = 140. Fixed h_R = 3 kpc; <v_R^2> exponential with scale
about 25 kpc fitted to the data. R0 = 8.178 kpc, z_sun = 20.8 pc, v_sun about (5.1, 247.3, 7.8) km/s.

| term (Fig. 5 legend) | size |
|---|---|
| tracer density functional form (power law -2.7 vs exponential) | about 1-3 % |
| tracer density scale length | about 1-3 % |
| split into two wedges (non-axisymmetry proxy) | about 1-3 % |
| R0 | < 1 % |
| Sgr A* proper motion (solar motion) | < 1 % |
| neglected term of Eq. 4 (d(nu <v_R v_z>)/dz, which the paper also calls the "asymmetric drift correction") | < 1 % to R = 20 kpc, "increases and dominates at larger radii" |
| **total** | "between 1% to 5% up to R = 22 kpc" (individual terms), total 2-4 %; about 15 % beyond 22 kpc |

**Origin of "1-5 % to 22 kpc, 15 % beyond":** Section 4 text: "The individual systematic uncertainties range between 1%
to 5% up to R = 22 kpc, with a total systematic uncertainty between 2−4%"; "At R>22 kpc, the total systematic
uncertainty is dominated by the neglected asymmetric drift correction term"; Fig. 5 caption "increasing to 15%". The
outer size is **not computed** from data: "the outermost data points suffer from the lack of stars". Not in the budget:
any distance-scale (spectrophotometric parallax) systematic, any parallax zero-point variation, the <v_R^2> gradient's
own uncertainty, selection function, disequilibrium. Star counts from Table 1 (record's `ou24_table1.json`): 2,023 stars
at R > 15, 244 at R > 20, 65 at R > 22, 18 at R > 25, 7 in the 27.31 kpc bin; per-bin statistical error 0.4-1.4 % to
21.7 kpc, then 3.2 %, 8.0 %, 2.5 %, 5.0 %, 9.9 % in the last five bins.

**Eilers, Hogg, Rix & Ness 2019** (arXiv:1810.09466, ApJ 871, 120). https://ar5iv.labs.arxiv.org/html/1810.09466 (read).
23,129 stars of 44,784, R = 5-25 kpc, about 10 % spectrophotometric parallaxes (Hogg+19). v_c(R0) = 229.0 +- 0.2 km/s;
slope -1.7 +- 0.1 (stat) +- 0.46 (sys) km/s/kpc.

| term | size |
|---|---|
| tracer scale length R_exp = 3 +- 1 kpc | about 2 %, "the dominant source of systematic uncertainty" |
| functional form (power law -2.7) | grows away from the Sun, 2-3 % for R <~ 20 kpc |
| cross term <v_R v_z> (neglected) | about 1 % to R about 18 kpc, larger beyond (not sized) |
| R0 (8.122 +- 0.031 kpc), Sgr A* proper motion | <~ 1 % |
| wedge split (two 30 deg wedges) | 2.02 km/s at R0 (<~ 1 %); sets the 0.46 km/s/kpc slope systematic |
| <v_R^2> gradient, distance-scale systematic | not tested |
| **total** | "2−5% level" out to about 20 kpc; <~ 3 % at the Sun; beyond 20 kpc rises (not sized) |

**What dominates where (both papers):** 6-15 kpc: the tracer density (scale length and form) and the wedge split,
each 1-3 %; R0 and solar motion < 1 %. 15-22 kpc: the same terms grow to 2-5 %. Beyond 22 kpc: the neglected
cross / asymmetric-drift term plus very few stars; Ou's 15 % is an assigned value, not a measured one.

For comparison, **Zhou et al. 2023** (arXiv:2212.10393, https://ar5iv.labs.arxiv.org/html/2212.10393, read): 254,882 LRGB
stars (APOGEE + LAMOST, GBDT distances about 10 %, trained on Gaia EDR3 parallaxes), 53,400 in the curve, about 2,460
at R > 15, 250 at R > 20, none beyond 25. Terms: scale length +0.57 / -0.46 % at the Sun, rising to 1.0-1.5 % at 25 kpc;
cross term < 1 % to 18 kpc; wedges <~ 1 %; APOGEE vs LAMOST < 1 %; dispersion profile about 1 %; slope -1.83 +- 0.02 +-
0.07 km/s/kpc; v_c(R0) 234.04 +- 0.08 +- 1.36 km/s.

## 4. Third-party Milky Way rotation curves from Gaia DR4

**None found** (2026-12-02 evening, EST). Searched:
- ESA DR4 papers list, https://www.cosmos.esa.int/web/gaia/dr4-papers (read): no rotation-curve, disc-kinematics or
  circular-velocity title; closest are "High-accuracy dynamics of the nearest stars", "Star Clusters ... dynamics",
  "Classical pulsating stars ... the Milky Way". The A&A DR4 topic page (https://www.aanda.org/component/toc/?task=topic&id=2502)
  returned HTTP 403.
- arXiv astro-ph.GA "new", Wednesday 2 December 2026 (https://arxiv.org/list/astro-ph.GA/new, read to entry 65 of
  about 70): no DR4 curve. Relevant non-DR4 items: arXiv:2612.01379 (outer-disc ridge biases the outer curve, section 6;
  Gaia release not stated); arXiv:2612.00171 (DESI DR2 halo Jeans mass profile, section 5; Gaia release not stated);
  arXiv:2612.02139 (WEAVE outer disc, validated on DR3); arXiv:2612.00255 (velocity-ellipsoid tilt, DR3).
- arXiv abstract search "Gaia DR4", newest 25 (newest submission 30 Nov) and title search "Gaia Data Release 4" (4
  results: FLAME paper arXiv:2607.00264, PSF, classification, microlensing): no curve.
- Web searches ("Gaia DR4" rotation curve / circular velocity, standard and extended): DR3-era work only, plus one
  pre-DR4 prediction deposit (https://zenodo.org/records/24202464), not a DR4 measurement.
- Timing: release-day submissions reach arXiv on the Thursday 3 December listing at the earliest; the collaboration's
  own Milky Way papers did not include a curve.

## 5. Ready-made distance catalogues and halo tracers

**Disc giants (join to DR4 by DR3 / EDR3 source_id through `dr3_neighbourhood`, 29 GB).**

| catalogue | stars | distance precision | outer reach | download | source |
|---|---|---|---|---|---|
| Ou+24 spectrophotometric parallaxes (MNRAS supplement) | 120,309 parent | median 8 % | 2,023 / 244 / 7 disc stars at R > 15 / 20 / 27 kpc | 119.9 MB zip (209 MB FITS); already used by SB1 (A1) | record; arXiv:2303.12838 |
| Hogg, Eilers & Rix 2019 | 44,784 | "a few to 15 percent", 10 % to 20 kpc heliocentric | Eilers' curve to 25 kpc | 2.6 MB FITS, Zenodo 10.5281/zenodo.1468053 (Gaia DR2 era) | https://arxiv.org/abs/1810.09468, https://zenodo.org/records/1468053 (read) |
| APOGEE DR17 astroNN VAC | 733,901 rows (row-matched to allStar) | about 10 % (Leung & Bovy 2019; retrained on EDR3); the weighted distance combines the NN distance with the Gaia parallax, so it is not independent of Gaia | similar to Ou's | 647,328,960 bytes, `apogee_astroNN-DR17.fits` | https://data.sdss.org/sas/dr17/env/APOGEE_ASTRO_NN/ (read); search snippets for the column meaning (unverified) |
| Zhou+23 LRGB (APOGEE + LAMOST) | 254,882 | 10-15 % (3-6 % against clusters) | about 2,460 / 250 / 0 at R > 15 / 20 / 25 in the curve sample | public release not stated | arXiv:2212.10393 (read) |
| Zhang, Green & Rix 2023 (XP) | 220 M stars, revised parallaxes + Teff, log g, [Fe/H], E | giant precision not on the abstract | G-limited (XP) | **41.0 GB** (10 x 1.5 GB parameters + 10 x 2.6 GB covariances, HDF5), Zenodo 10.5281/zenodo.7692680 | https://zenodo.org/records/7692680 (read) |
| Andrae, Rix & Chandra 2023 (XP) | 175 M [M/H]; 17.5 M "vetted" bright giants (G < 16) | **no distance product** found on the abstract | - | not read | https://arxiv.org/abs/2302.02611 (read) |
| Mukherjee et al. 2026 (6D compilation, 14 surveys x DR3) | 32,552,876 | 2.7 % (<= 15 kpc), 29 % (15-250 kpc), RV 8.3 % median fractional | 517,123 halo stars beyond about 10 kpc | **not public until accepted** (on request) | https://arxiv.org/abs/2609.28652 (read) |
| DR4's own `ap_xp` / `gaia_source.distance_gspphot` | 1.0 B / 2.0 B | not documented for distant giants on pages read | prior to 100 kpc | 298 GB (`ap_xp`) or columns of `gaia_source` | section 1 |

Counts at R > 15 / R > 27 kpc for the XP and astroNN catalogues: **not published on the pages read** (would need the
files). The DR3-era rotation-curve samples all thin out to tens of stars past 22-25 kpc.

**Halo tracers, 27-60 kpc.**

| tracer / catalogue | stars | distance precision | notes | source |
|---|---|---|---|---|
| LAMOST DR8 K giants (Zhang et al. 2023, AJ 165, 224; VizieR J/AJ/165/224) | 19,544 | about 11 % | 6,320 beyond 20 kpc, 273 beyond 50 kpc, 4-126 kpc | https://arxiv.org/abs/2305.03311 (read) |
| DESI DR1 SpecDis giants (Li et al. 2025, DESI DR1 VAC) | > 4 M stars in all | 7-23 % by S/N; no significant bias to 100 kpc | giants with < 25 % errors: > 74,000 within 50 kpc, about 1,500 beyond | https://arxiv.org/html/2503.02291v3 (search snippets, unverified) |
| DESI DR2 RR Lyrae + BHB (Valluri et al. 2026) | > 4,300 RRL + 4,500 BHB to 80 kpc | - | M(<80 kpc) = 6.41 +0.59/-0.53 x 10^11; beta 0.54-0.85 (radial); mocks: < 7 % bias, about 10 % scatter in M(<80) (about 3.5 % / 5 % in V_c, estimate) | https://arxiv.org/abs/2612.00171 (read) |
| Bird et al. 2022 (LAMOST + SEGUE K giants, SEGUE BHB) | - | - | M(< about 70 kpc) 4.3 +- 0.95 (rand) +- 0.6 (sys) x 10^11 (K giants); "The tracer density profile remains a limiting systematic" | https://arxiv.org/abs/2207.08839 (read) |
| Gaia DR4 `vari_rrlyrae` / `vari_cepheid` | 246,380 / 19,339 rows (no distance column; ESA story: 221,013 RRL and 4,154 Cepheids with distances in the Clementini paper) | - | OCR1's inputs | DR4LIT1 SCAN 3.0; OCR1 criteria |

**What OCR1 already covers (do not duplicate):** a Cepheid disc curve (DC) 4-35 kpc from DR4 `vari_cepheid` with
its own Wesenheit distances (6 % per star, 3 % scale term), no asymmetric-drift correction; a halo curve V_c = V40
(r/40)^s over 20-80 kpc from DESI DR1 BHB (HB, line of sight, DR4 PMs through `dr3_neighbourhood`) and DR4 RRab (HR,
proper motions, M_G = 0.32 [Fe/H] + 1.11, 7 %), RRL3R broken density law, RAW1 beta bins, spherical Jeans. Expected
errors from its twins (`ocr1_twins.out`, 20 mocks, about 5,600 RRab / 1,430 BHB): per point at V30 / V40 / V50 / V60
about **5.5 / 3.8 / 4.4 / 5.7 km/s (HR)** and **5.0 / 4.2 / 5.1 / 6.3 km/s (HB)**, i.e. 2-3.5 % (the four points
share two parameters); halo slope sigma_s **0.044 (HR)**, 0.064 (HB), of which the stars give only 0.015 (HR): the
density profile (a_out +- 0.115) and beta dominate. Forecast separation of form B's band from LCDM's predicted band
0.57 / 0.70 sigma (A1: cannot decide). A2 found and corrected a slope bias (+0.0109 HR, -0.0181 HB). OCR1 does not use
K giants, DESI DR2 or SpecDis, and does not model LMC reflex.

**Dominant halo systematics (literature):** (a) velocity anisotropy beta (mass-anisotropy degeneracy; Valluri+26
0.54-0.85; older: beta about 0 at 26 kpc, 0.4 +- 0.2 beyond 50 kpc, per a search snippet); (b) the tracer density
slope (Bird+22 "limiting"); (c) LMC disequilibrium: ignoring it biases equilibrium mass estimates high "by as much as
50%" for a Watkins-type estimator, depending on LMC mass and radius, largely removed by subtracting the mean velocity
(Erkal et al. 2020, https://ar5iv.labs.arxiv.org/html/2001.11030, search snippet); Deason et al. 2021's correction moved
their mass by <~ 2 %; the inner Galaxy moves at about 40 km/s relative to halo stars at 100 kpc (Chandra et al. 2024/25,
https://arxiv.org/abs/2406.01676, read); the 2026 review puts the reflex at "tens of km s−1" and comparable to the
dispersion at r >~ 100 kpc (less at 30-60 kpc); (d) Sagittarius (masked by OCR1).

## 6. Literature view of the systematic floor at 6-27 kpc

| source | floor found | radii | source URL |
|---|---|---|---|
| Authors' own budgets (Eilers+19, Ou+24, Zhou+23) | 1-3 % per term, 2-5 % total | 6-22 kpc | above |
| Ou+24 | 15 % (assigned, star-starved) | > 22 kpc | above |
| Koop et al. 2024 (A&A 692, A50; DR3 RVS + Sgr-like N-body + Auriga) | true vs Jeans curve "as high as 15%", "likely of order 10%" for the Milky Way; Jeans "less robust at large radii"; a truncated tracer density gives a falsely steep decline; <v_R^2> flattens at R >~ 12.5 kpc | all R, worse outward | https://arxiv.org/abs/2405.19028 (read) |
| Ou, Necib, Wetzel et al. 2025 (FIRE-2, three galaxies) | "5-20%" deviation; four failure modes: selection (+6-16 %), drift-correction / density model (-7 to -16 %), axis asymmetry (60 deg wedges scatter 5-15 km/s; 1-17 %), disequilibrium (0.3-7 %; up to 20 km/s after a merger); net bias **low** at large R; "typically >5%", "~20% at the outer disk"; statistical about 0.5 % | outer disc beyond 17-22 kpc | https://arxiv.org/html/2503.05877v1 (read) |
| Wang, Huang, Wang, Li & Fan 2026 (arXiv:2612.01379) | an outer-disc ridge (Monoceros / TriAnd) at 14.5-25 kpc, more than half of the local sample, with inward radial motion and slower rotation; correcting for it raises the curve by **up to 20 km/s beyond 18 kpc**, from steeply declining to nearly flat | > 18 kpc | https://arxiv.org/abs/2612.01379 (read; Gaia release not stated) |
| Rotation-curve review 2026 (arXiv:2608.10189) | distance-scale offset of 5 % gives about 10 km/s at 200 km/s; Sgr bending waves 1-2 kpc, non-circular motions 10-20 km/s at R about 20 kpc; warp beyond 12 kpc; correlated fluctuations < 10 km/s over 1.5-2.5 kpc (a diagonal likelihood overstates independent points); a 30 % error in asymmetric drift gives only 1-3 km/s at R > 20 kpc; recommends a 3D Jeans analysis validated on simulations, spherical / oblate Jeans at large R; no DR4 forecast | 15-27 kpc | https://arxiv.org/html/2608.10189v2 (read in three parts) |
| Klačka & Šturc 2025 | the published Ou / Jiao / Sylos Labini potentials are almost spherical beyond 20 kpc, inconsistent with the axisymmetric-disc Jeans assumption used to derive them | > 20 kpc | https://arxiv.org/abs/2507.23551 (read) |
| Jiao et al. 2023 (A&A 678, A208) | Keplerian decline 19-26.5 kpc (about 30 km/s drop), flat rejected at 3 sigma, M = 2.06 x 10^11; "robust assessment of the systematic uncertainties" (terms not on the abstract; the A&A page returned 403) | 19-26.5 kpc | https://arxiv.org/abs/2309.00048 (read) |
| Nelson, Sofue & Williams 2026 (A&A 713, A339) | the Gaia stellar curve is lower than the gas curve, by a gap that grows with R (numbers not on the abstract) | outer disc | https://arxiv.org/abs/2606.11872 (read) |
| Põder et al. 2023 (A&A 676, A134) | Bayesian Jeans, about 0.6 M RGB, 5-14 kpc, v_c(R0) 233 +- 7 | 5-14 kpc | search snippet (unverified) |
| Beordo et al. 2024 (MNRAS 529, 4681) | 719,143 young disc stars, |z| < 1 kpc, to R about 19 kpc; models statistically equivalent | to 19 kpc | search snippets (unverified) |
| Action-based vs Jeans | **no direct outer-disc comparison found** | - | search |

**Defensible fractional accuracy per bin (reading of the above, not a published single number):**
- **6-15 kpc:** internal budgets 1-3 %; simulation tests say 5-10 % is possible (wedge / non-axisymmetry scatter
  1-5 % in the quiet FIRE galaxy). A 3 % per-bin systematic is the floor the observers defend; 5 % is what simulation
  papers would defend.
- **15-22 kpc:** 3-5 % from the observers; 5-10 % once the ridge (up to 20 km/s, about 10 %, beyond 18 kpc), Sgr
  non-circular motions (10-20 km/s at about 20 kpc) and the distance scale (5 % distances -> about 5 % in V) are counted.
- **22-27 kpc:** 15 % (Ou, assigned) to 20 % (FIRE); 10-40 km/s at 20-25 kpc; few stars (tens per bin in DR3 APOGEE
  samples).
- Two terms are **correlated across bins** and so do not average down: the distance scale (a parallax zero-point
  error delta at training parallax p gives a scale error of about delta / p, e.g. 10 µas at 0.5 mas = 2 %; DR4's global
  zero point moved by 20-30 µas against DR3, estimate) and the tracer density model. The sign found in simulations is
  that Jeans curves come out **low** at large R.

---

Sources read are named beside each fact. Not read: the DR4 papers themselves (Lindegren et al. 2026 parallax-bias
recipe, Hernández et al. 2026 astrometry, Katz 2026 RVs, the AP papers), the A&A topic page (403), the CDN listing
(JavaScript), Fig. 1 of the FIRE paper (per-radius curve), the full texts of Jiao+23, Koop+24, Põder+23 and Beordo+24.
