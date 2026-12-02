# PROVISIONAL web scan, 2026-12-02, information only, no verdict weight

DR4LIT1: what ESA and the Gaia Collaboration published with Gaia DR4 on release day, scanned from the web. Read-only:
no archive query, no data file or table downloaded, no PDF saved, no login. Nothing here is scored or compared with
any registered prediction, and nothing here says the data favour or disfavour any theory. Scoring is a separate,
gated step.

**How the pages were read.** Every page was fetched with an automated reader that converts the page to text and
answers a question about it with a small model. "Read on primary page" below means the fetched page was the ESA /
DPAC / arXiv primary page, but the wording passed through that reader; quotes are what the reader returned as
verbatim and must be checked by eye before anything relies on them. "Unverified" means seen only in a search snippet or
a secondary source. Several long pages were read only in part (noted where it matters).

## 0. Release status

- DR4 is out. The DR4 content page says the original DR4 data is now available from the Gaia ESA Archive; baseline
  25 July 2014 to 20 January 2020 (66 months), reference epoch J2017.5, about 2.8 billion sources processed, about
  2.0 billion in `gaia_source`. https://www.cosmos.esa.int/web/gaia/dr4 (read on primary page)
- The older "Data Release 4" landing page still reads in the future tense (stale cached copy or not yet updated).
  https://www.cosmos.esa.int/web/gaia/data-release-4 (read on primary page)
- Tables named on the content page: `all_source_astrometry`, `all_source_photometry`, `all_source_rvs` (about 312 M
  rows), `all_source_flags`; NSS: `nss_two_body_orbit` (about 5.9 M), `nss_acceleration_astro` (about 3.4 M),
  `nss_resolved_pair` (about 22.8 M), `nss_multiplicity` (about 229 M), `nss_multiple_orbits` (about 16.7 K),
  `nss_masses` (about 4.3 M), `nss_epoch_flags` (about 2.7 B), plus five `_supp` tables for bright-source NSS solutions;
  `spurious_signal` (about 1.98 B); `dr3_neighbourhood` (about 2.45 B); `epoch_astrometry` (about 129.6 B rows, via
  DataLink). Same URL (read on primary page). The page says table contents may still change.

## 1. Known issues and caveats

Source for every item in 1A: https://www.cosmos.esa.int/web/gaia/dr4-known-issues (read on primary page; 35 issues,
all dated 2 December 2026).

### 1A. Known-issues page, items touching the registered tests

| topic | what ESA says (paraphrase unless quoted) |
|---|---|
| Missing parallax / proper motion | About 3 million NSS-derived sources in `gaia_source` have no parallax or proper motion because of a bug in building `gaia_source`; values can be recovered from `nss_acceleration_astro` and `nss_two_body_orbit`. Quoted: "This error also had a colateral effect in the construction of table 'dr3_neighbourhood'" (fewer than 20 high-proper-motion sources left unmatched, omicron2 Eridani B among them). |
| Duplicates | 118,920 source pairs in `gaia_source` closer than the 120 mas duplicate threshold. |
| Zero astrometry (SEAPipe) | 21,584 sources with parallax or proper motion recorded as zero when it should not be. |
| Spurious sources (SEAPipe) | 942 sources within 75 mas of another source that should have been removed; no column marks them; a list is provided. |
| Secondary-source errors (SEAPipe) | Formal astrometric errors of secondary sources are underestimated and correlated with the primary's. Quoted: "The astrometric solutions as such are not considered invalid but their formal errors cannot be trusted." |
| Radial velocities | `has_epoch_rv` is wrongly true for about 296 million sources; only about 40 million have epoch RVs; filter on `external_apparent_grvs < 14` instead. |
| NSS flag | The `non_single_star` bit is unset for some EclipsingSpectroSB1/SB2 and pulsation solutions and for about 619 OrbitalAlternativeMultiple sources. |
| NSS spectroscopic | Spurious `rvs_two_body_orbit` entries (preliminary orbits used in some line-integral solutions): 527,603 of 638,966 rows kept in the reliability sample; removal flags provided. 560 EclipsingSpectroSBx solutions that should have been excluded are retained; 686 need component swapping. |
| NSS bright sources | Solutions missing because of an epoch-flag inversion, mainly bright sources, published in supplementary tables; the resolved-pair supplementary table lacks 274 pairs brighter than G = 7. |
| NSS resolved pairs | No epoch flags for about 945,000 DiverseAcceleration / DiverseJerk pairs; some `nss_resolved_pair` / `nss_two_body_orbit` fields always null or zero. |
| Scan-angle signals (variability) | About 16 % of classified variables have periods near scanning-law frequencies (30 % of those with false-alarm probability below 1 %). Quoted: "A low false alarm probability therefore offers no protection against scanning-law related and scan-angle-dependent signals." ESA points to the `spurious_signal` table. |
| Quasar parallaxes | Some quasar and galaxy subsets selected by structure-sensitive statistics show corrected parallaxes biased negative by 100 microarcsec or more; cause not understood. |
| CRF4 / DR3 | 10,119 Gaia-CRF4 sources carry DR3 source_ids that do not exist in DR3. |

Words searched for on that page and **not found** (read on primary page): `ruwe`, `ipd_frac_multi_peak`,
`spurious_class`, `scan_direction`. Nothing on the page is specific to astrometry of bright stars within 250 pc, beyond
the bright-source NSS item above.

### 1B. Caveats in the DR4 online documentation

- **Astrometric systematics** (section 4.6.3):
  https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/sec_cu3ast_syst.html
  (read on primary page). Median quasar parallax -46 microarcsec (DR3 -20). A `tentative_parallax_bias` column is
  provided, said to have weaker colour dependence especially for G < 13. Parallax small-scale RMS 7.7 microarcsec at 5 deg
  smoothing; proper-motion RMS 3.5 microarcsec/yr per component (DR3 9.9). A DR4-specific "proximity bias" up to about
  13 microarcsec for separations under 1 arcsec, much smaller beyond about 2 arcsec, possibly absent for G < 13. Quoted:
  "As was the case in previous releases, systematic errors (biases) in the astrometry of Gaia DR4 do exist." No separate
  figure for G < 17 or for stars within 250 pc was seen; scan-angle systematics are not analysed on that page.
- **Filtering for higher-quality astrometry** (section 4.6.5):
  https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/ssec_cu3ast_recomm_quality_astro.html
  (read on primary page). Two worked examples, not a single recommended cut: "quality_flag=0 & astrometric_gof_al<8 &
  astrometric_sigma5d_max<5 mas" and a stricter subset adding 6-parameter solutions only and `blended = 0`. The page
  names `spurious_class`, `unreliable_astrometry` and `visibility_periods_used` as useful criteria with no thresholds,
  does not mention `ruwe` or `ipd_frac_multi_peak`, and warns that the stricter subset more strongly disfavours binaries
  and crowded fields.
- **RUWE** (`all_source_astrometry` and `gaia_source` data-model pages, read on primary page): float; a well-behaved
  source is expected near 1.0; null for two-parameter solutions and for astrometry from several NSS and special
  pipelines; ESA says `astrometric_gof_al` is "probably more useful than ruwe as a general goodness-of-fit measure". No
  numerical RUWE cut (such as 1.4) was found in the DR4 pages read.
- **ipd_frac_multi_peak** (same pages): byte, 0-100, percentage of successful-IPD windows with more than one peak; zero
  when the astrometry does not come from AGIS; some multi-peak transits come from unrelated sources in the other field of
  view. No threshold given.
- **unreliable_astrometry** (`all_source_astrometry`, read on primary page): boolean, evaluated only for 6-parameter
  AGIS solutions with `quality_flag = 0`; set when there is a higher-than-usual risk that the solution is wrong (one
  trigger is R = astrometric_sigma5d_max / gamma4(G) > 1.2); ESA says it is raised for many useful solutions and is to be
  used with discretion.
- **Radial velocities** (`all_source_rvs`,
  https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html,
  read on primary page, first 100,000 of 130,182 characters): `rv_chisq_pvalue` is a column here ("the P-value for
  radial velocity constancy"). Recommended selection of RV variables: "rv_chisq_pvalue <0.01 and rv_renormalised_gof >4
  and rv_nb_stat_transits_robust ≥10". Raw errors are said to be underestimated and calibrated: a 0.112 km/s floor in
  quadrature, then a factor 1.0 (G_RVS <= 11), 1.3 (11-14), polynomial fainter. RVs invalidated for
  `external_apparent_grvs > 16`. `gaia_source` holds valid RVs only; `all_source_rvs` holds valid and invalid. In
  `gaia_source`, RVs with `fraction_double_lined >= 0.1` are invalidated, and `rv_assumed_sb2`,
  `rv_single_outlier_probability`, `rv_invalid_reason`, `has_systemic_rv` are new fields (gaia_source page, read on
  primary page in two parts).
- **Resolved pairs, known issues and shortcomings** (section 11.4.8,
  https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_resolved/ssec_cu4nss_resolved_known_issues_and_DR5_improvements.html,
  read on primary page): no chromaticity correction in the joint pair astrometry; no unit-weight-error renormalisation
  (so `gof_with_astrometric_jitter` is overestimated); the parallax zero-point correction is not easily applicable to
  pair components; no model for scan-angle effects of an unrecognised close companion; no Keplerian model in the
  resolved-pair pipeline; `nss_resolved_pair_supp` lacks the 274 G <= 7 pairs and instead holds 5,666 pairs with
  10 <= G <= 13; columns `flags`, `astrometric_n_obs_al_secondary`, `astrometric_n_good_obs_al_secondary` are null.
  Separation range and chance-alignment rejection are not stated on the pages read (11.4.1 intro read; 11.4.3 not read).
- **Resolved pairs, scale** (ESA story, https://www.cosmos.esa.int/web/gaia/dr4-binary-stars, read on primary page):
  pairs separated by up to 4 arcsec; about 170 million candidates reduced to 22,829,105 physical pairs; about 20 million
  "fixed" pairs; 1.8 million with relative linear motion; about 940,000 candidate triples / quadruples. The story's text
  total ("more than 28 million") and table total (32,239,379) differ without explanation.

### 1C. `dr3_neighbourhood`: how ESA says a DR3 source's DR4 counterpart is found

https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_cross_match/ssec_dm_dr3_neighbourhood.html
(read on primary page). Columns: `source_id` (DR4), `dr3_source_id`, `angular_distance` (mas, DR4 positions propagated
by proper motion to J2016.0 where available), `magnitude_difference` (G, DR4 minus DR3), `proper_motion_propagation`
(boolean), `probable_match` (boolean). No rank column. Quoted: "Most sources associated with the same object can be
identified by sharing the same source_id in both releases." `probable_match` is true when separation < 60 mas and
-0.25 < delta G < 0.35 mag (asymmetric because of the passband and zero-point change), described as "probably
conservative". A DR4 source may have zero, one or several DR3 neighbours. The DR4 content page adds that a DR3 source's
DR4 record cannot simply be looked up by source_id and that this table must be used (https://www.cosmos.esa.int/web/gaia/dr4,
read on primary page; the two pages differ in emphasis). The table carries a known issue (1A, first row).

## 2. `spurious_class` and scan-angle signals in ESA's documentation

- **Where it lives:** `spurious_class` is a column of `all_source_astrometry`
  (https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_astrometry.html,
  read on primary page). It was **not** seen on the `gaia_source` page (read in two parts) nor on the `all_source_flags`
  page (both read on primary page); absence from `gaia_source` is unverified beyond those reads.
- **What it is:** a byte **bit field (categories)**, not a boolean and not a continuous score. Quoted: "This field flags
  whether the source_id of interest was classified as potential spurious candidate" ... "When this flag is set to 0, the
  source is not considered a spurious candidate." Bits as returned: bit 0, no valid AGIS observations because of attitude
  gaps; bit 1, processing issues (cross-match code limitations, spurious detections); bit 2, no AGIS solution in DR4
  (redundant with bit 1 of `quality_flag`); bit 3, a single on-board detection with no on-ground IDU solution; bit 4,
  sources on the spike patterns around a bright source; bit 5, all matches associated with solar-system-object transits.
- **Recommended value or threshold:** none stated in the column description. Section 4.6.5 lists `spurious_class` as a
  useful criterion with no threshold (1B). The natural reading "0 = not a candidate" is ESA's definition, not a stated
  filtering recommendation.
- **scan_direction_* columns:** `scan_direction_strength_k1..k4` (float, 0 to 1; quoted: "0 means that the scan
  directions are well spread out in different directions") and `scan_direction_mean_k1..k4` (degrees, between -180/k and
  +180/k) are in `all_source_astrometry` (read on primary page). They were not seen on the `gaia_source` page (unverified
  absence). No threshold is given.
- **spurious_signal table** (scan-angle photometric and astrometric statistics),
  https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_spurious_signal.html
  (read on primary page): all numeric columns; G-band periodogram and scan-angle harmonic fits (K2/K4 amplitudes,
  significances, F2); an astrometric circular-orbit periodogram with a K3/K5 scan-angle model (`astro_scanangle_ampl35`
  etc. in mas). Stated guidance: `phot_g_corr_ipd` values near -1 show strong scan-angle signals and "it is recommended
  to rejected sources with an absolute value above a certain threshold" (no number given); for
  `astro_circ_scanangle_freq_offset`: "An absolute threshold (of e.g. <1.5⋅10−3) can be used to select sources"
  unaffected by scan-angle signals; `astro_circ_freq` "should only be used as a trigger to do more detailed analyses".

## 3. Papers publishing results from DR4 data

### 3.0 The collaboration's own DR4 paper list

https://www.cosmos.esa.int/web/gaia/dr4-papers (read on primary page): 87 entries, most marked available, some
"Expected 2027"; ESA says most will be compiled into an A&A Gaia DR4 Special Issue. Links point to one A&A topic page
(https://www.aanda.org/component/toc/?task=topic&id=2502, returned HTTP 403 to the reader, not read) or to one shared
ESA SharePoint folder (not opened: a shared personal cloud folder of files, outside a page read). **No title on the list
is a Milky Way rotation curve, K_z / local dark-matter density / Oort constants, escape speed, wide-binary gravity test
or halo mass profile.** Titles that touch the registered tests' inputs (content not read):

- "Gaia Data Release 4: Content and properties" (Gaia Collaboration, Brown et al., per the ESA Milky Way story).
- "Gaia Data Release 4: The astrometric solution"; "A tentative recipe for the parallax bias versus magnitude, colour,
  and position"; "Catalogue validation"; "Astrometry of the brightest stars from non-nominal observations".
- "Gaia Data Release 4: High-accuracy dynamics of the nearest stars" (performance verification; content unknown).
- "Gaia Data Release 4: Astrometric processing of resolved pairs" (Dsilva et al., per the ESA binary story);
  "Astrometric binaries" (Arenou et al.); "Mass-luminosity relation" (Babusiaux et al.); "Single-lined spectroscopic
  binaries and multiple systems".
- "Gaia Data Release 4: Epoch Radial Velocity Spectrometer spectra and radial velocities"; "Derivation and publication
  of the RVS data products"; "Properties and validation of the radial velocities" (Expected 2027).
- "Gaia Data Release 4: Classical pulsating stars, a gold mine for exploring the Milky Way in space and time"
  (Clementini et al.; distances for 221,013 RR Lyrae, 4,154 classical Cepheids, 5,992 Miras per the ESA Milky Way story).

The ESA Milky Way story (https://www.cosmos.esa.int/web/gaia/dr4-milky-way, read on primary page) gives no rotation
curve, circular velocity, K_z, local density, Oort constants, escape speed or halo mass.

### 3(a)-(e): results

| item | found | details |
|---|---|---|
| (a) circular-velocity / rotation curve from DR4 | **nothing found** | — |
| (b) K_z, local dark-matter density, Oort constants from DR4 | **nothing found** | closest: arXiv:2611.33660 (Kim et al., 24 Nov 2026), local dark-matter density by deep learning, on **DR3** (abstract seen through the arXiv search page, read on primary page); not a DR4 product |
| (c) escape speed from DR4 | **nothing found** | — |
| (d) wide-binary test of gravity from DR4 | **nothing found** | — |
| (e) outer disc / halo mass profile to 100-200 kpc from DR4 | **nothing found** | — |

## 4. Searches that came up empty (2026-12-02)

- arXiv full-text search for "Gaia DR4", newest first, 100 results
  (https://arxiv.org/search/?query=%22Gaia+DR4%22&searchtype=all&abstracts=show&order=-announced_date_first&size=100;
  read on primary page, first third of the result page): 16 submissions from 20 to 30 November 2026; all DR3, forecasts
  or methods (orbit fitting, microlensing, exoplanet forecasts); none uses DR4 data for (a)-(e).
- arXiv astro-ph.GA "new" listing for Wednesday 2 December 2026 (https://arxiv.org/list/astro-ph.GA/new, read in three
  parts on the primary page): one DR4 mention (arXiv:2612.00258, a DR4 forecast for a gravitational-wave bound); nothing
  for (a)-(e).
- arXiv astro-ph.SR "new" listing for 2 December 2026 (https://arxiv.org/list/astro-ph.SR/new, read in two parts):
  no DR4 entries; four wide-binary entries, all DR3 / Euclid / catalogue work, none a gravity test on DR4.
- Web searches (standard and extended): "Gaia DR4 Milky Way rotation curve circular velocity arXiv"; "\"Gaia DR4\"
  vertical force Kz local dark matter density Oort constants"; "\"Gaia DR4\" escape speed OR \"wide binaries\" OR \"halo
  mass\" December 2026"; "\"Gaia Data Release 4\" \"nearest stars\" OR \"astrometric solution\" OR \"catalogue
  validation\" arXiv 2612". Every hit was DR2 / DR3 work or ESA pages; no DR4 result for (a)-(e).
- Timing note: papers submitted on release day appear on arXiv the next announcement day at the earliest, so empty
  listings today are expected and say nothing about what exists in preparation.

## 5. Mapping to the registry (no scoring)

Registry read: `closure_2026_11_12/DR4MAP_gaia_dr4_registry_map/DR4_MAP.md` sections 1 and 5;
`closure_2026_11_24/MWB1_milky_way_dr4_scorer/README.md`. MWB1's measurement-JSON schema lives in its script's
docstring, which this scan was not allowed to read; admission below is judged only from the README.

**Milky Way rows (MWB1; DR4MAP M1-M9).** MWB1 accepts one measurement JSON per qualifying published DR4 analysis (a
circular-velocity curve with per-point errors for the P2 vector, the 15-27.5 kpc slope, V(20), V_c(R0); a K_z(R0, 1.1)
value for the vertical bracket). No published DR4 analysis of these quantities was found, so **no product today could
feed MWB1** and nothing is admitted or refused. The ESA catalogue tables are raw inputs to such an analysis, not a
published measurement, and are outside MWB1's stated input. Matrix rows M1-M5 and CFG553 / S3 / GD1 (M6-M8) likewise
have no DR4 analysis to read; DR4MAP section 5 already lists them as "not on the day".

**Wide-binary rows (S1 governing prediction, S2 governing rule, P5 / P8 Arm C rows, P6, P9 R rule via CFG816).**
These are scored by the record's own pipeline from archive data, not from literature, so no paper feeds them. The ESA
items in sections 1 and 2 bear on the release-day steps that build the catalogue (DR4MAP section 5 steps G1-G8, G11,
O12, G14), and are listed here for the operator, without judgement:

- the 3 million NSS-derived sources without parallax / proper motion in `gaia_source` (affects what the base extract
  sees for binaries, and `dr3_neighbourhood`);
- `spurious_class` is a bit field in `all_source_astrometry`, not in `gaia_source` as far as read, with no ESA threshold;
  `scan_direction_*` likewise in `all_source_astrometry`;
- `ruwe` and `ipd_frac_multi_peak` carry no ESA threshold in DR4; ESA prefers `astrometric_gof_al`;
- `rv_chisq_pvalue` sits in `all_source_rvs` (consistent with the 2026-12-02 VET1 note in the record) with ESA's
  three-condition RV-variable selection quoted in 1B;
- the NSS table set differs from DR3 (seven main `nss_*` tables plus five `_supp` tables, including `nss_resolved_pair`
  with 22.8 M pairs to 4 arcsec and `nss_multiplicity`); how this maps onto the "six A17 tables" in DR4MAP step G5 is a
  question for the operator, not settled here;
- `non_single_star` (short, bit flag) is in `all_source_flags`, with the known issue that some solution types lack the
  bit (relevant to D7 N5's `--declare-neutral non_single_star`);
- the `dr3_neighbourhood` matching rule (`probable_match`: < 60 mas and -0.25 < delta G < 0.35) for any step that carries
  DR3 identifiers into DR4.

**Void / stale rows** (P1, P2, P10, S7-S12): nothing found bears on them.

## 6. Could not reach

- A&A Gaia DR4 special-issue topic page: HTTP 403 to the automated reader.
- The shared ESA SharePoint folder holding many DR4 papers: not opened (shared personal cloud folder; out of scope for a
  page read).
- The full text of every DR4 collaboration paper, including "Content and properties", "Catalogue validation", "The
  astrometric solution" and "High-accuracy dynamics of the nearest stars": not read, so any caveats they carry for bright
  stars within 250 pc are not in this scan.
- Long documentation pages read only in part: the DR4 documentation index (first 100,000 of 672,329 characters), the
  arXiv "Gaia DR4" search result page (first 100,000 of 300,983), `all_source_rvs` (first 100,000 of 130,182).
- Sections 11.1.x (NSS overview, numbers per model), 11.4.3 (resolved-pair processing and chance-alignment rejection) and
  11.8 (combined solutions, post-treatment) of the NSS chapter were not read.
