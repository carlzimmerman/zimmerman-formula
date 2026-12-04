PROVISIONAL web scan, information only. No number here has been checked against a primary data file or a PDF.

# DR4LIT3: post-release literature scan, day two (Gaia DR4, released 2026-12-02)

- Scan time: 2026-12-04, about 01:30 to 02:00 UTC.
- Builds on DR4LIT2 (`closure_2026_12_03/DR4LIT2_post_release_scan/SCAN.md`); items listed there are not repeated except as updates.
- Every summary below came through a web page summariser (WebFetch / WebSearch). "Opened" means the abstract or record
  page itself was read through the summariser; "listing" means only the arXiv listing text (title and abstract as shown
  in the daily list) was read; "title only, not opened" means only a title was seen. Nothing here confirms, supports or
  rules out anything; each line states only what the posting claims.
- The newest arXiv daily listing the server returned at scan time was dated **Thursday, 3 December 2026** (astro-ph,
  astro-ph.GA, .SR, .CO, .EP and gr-qc). A Friday 4 December listing was not served at scan time, so items announced
  in it are NOT covered.
- arXiv full-text search for "Gaia DR4" still returned 147 results (same count as DR4LIT2), newest submitted 2 Dec 2026.
- Records from this repository's own Zenodo deposits that appeared in searches are excluded from the tables.

## Queries run

Web search (generic wording only):
1. Gaia DR4 wide binaries gravity test arXiv December 2026 (extended)
2. Gaia DR4 acceleration of the solar system quasars Gaia-CRF4
3. Gaia DR4 Milky Way rotation curve circular velocity 2026
4. Gaia DR4 wide binaries MOND result hidden triples veto (extended)
5. Chae Gaia DR4 wide binary gravitational anomaly
6. El-Badry Gaia DR4 wide binaries catalog
7. Banik Gaia DR4 wide binaries MOND
8. "DR4" wide binaries gamma 0.99 hidden triple veto analysis (extended)
9. Gaia DR4 local dark matter density vertical force Oort constants first results
10. Gaia DR4 Oort cloud comets Galactic tide 2026
11. "Global Patterns in the Quasar Proper Motions" Gaia Data Release 4
12. "1,554" pairs Gaia DR4 wide binaries
13. Gaia DR4 wide binaries MOND reddit OR bluesky OR twitter day one analysis (extended)

Pages and listings read:
- arXiv daily "new" listings: astro-ph.GA (whole page, 3 parts + tail), astro-ph.SR (first 100k characters), astro-ph.CO
  (first 100k), astro-ph.EP, gr-qc (first 100k), astro-ph (first 25), astro-ph.GA pastweek header.
- arXiv searches (newest first): "Gaia DR4" all fields (first ~58 of 147); "wide binaries" (first 33); "MOND" (first
  page); "quasar proper motions"; abstract search "DR4" AND "rotation curve".
- arXiv abstract pages: 2612.03531, 2612.01848.
- ESA Gaia DR4 papers list: https://www.cosmos.esa.int/en/web/gaia/dr4-papers (87 entries).
- Zenodo API searches (newest first): "DR4" AND "wide binaries" (three parts); "Gaia DR4" AND (rotation curve OR circular
  velocity OR vertical force OR dark matter OR acceleration); "DR4" AND (MOND OR modified gravity OR Oort cloud OR low
  acceleration) (first part). Zenodo record pages: 24791930, 24797495, 24764616, 24803018.
- GitHub pages: HBoufourou/paperI-wide-binaries, derek/transit-trials PR #284, EosRock62/gaia-wide-binary-orientation.

## 1. New items since DR4LIT2

| # | title | authors | id / URL | posted | one-line claim | sample, headline number | read |
|---|---|---|---|---|---|---|---|
| 1 | Four for four: on Gaia DR4 wide binaries, all four readings of MM registered before the release beat Newton | U. Lanciano | https://doi.org/10.5281/zenodo.24791930 | 2026-12-03 | Scores four pre-registered modified-dynamics readings against Newton on DR4 wide binaries with a registered likelihood; all four exceed the author's threshold; direction dipole compatible with zero in four separation bands | 167,301 El-Badry et al. 2021 pairs re-measured in DR4; low-acceleration band 1,739 pairs (913 in DR3); NSS not removed; Delta logL +11.1 to +18.2 vs Newton; no gamma stated | opened (record page) |
| 2 | The dynamics of MM ... with a registered test on Gaia DR4 wide binaries | U. Lanciano | https://doi.org/10.5281/zenodo.24788846 | 2026-12-03 | Theory record describing the registered DR4 test whose result is item 1 | none | metadata only |
| 3 | Pre-registration: Wide Binaries Beyond 250 pc in Gaia DR4: Orientation and Boost-Size Tests of Modified Inertia | S. Albon | https://doi.org/10.5281/zenodo.24797495 | 2026-12-03 | Registers a 250-800 pc orientation test and a 2-50 kAU mixture-model boost test; also discloses an unblinded DR4 orientation statistic inside 250 pc, below its own registered minimum N, so no decision | 1,223 pairs inside 250 pc; D = -0.033, range [-0.190, +0.165] (range not labelled) | opened (record page) |
| 4 | A Multi-benchmark Validation of the Gaia DR4 astrometric systematics | Y. Ding, S. Liao, M. G. Lattanzi, Q. Xu, Q. Wu, K. Zhu, Z. Qi | https://doi.org/10.5281/zenodo.24764616 | 2026-12-03 | Compares DR3 and DR4 astrometric offsets on quasars, wide binaries, LMC, globular clusters and model-parallax stars; DR4 zero point more negative; residual magnitude, colour and position dependence; wide binaries show better differential parallax consistency | quasar mean parallax about -21 (DR3) and -48 (DR4) microarcsec; shift -25 to -33 microarcsec for model samples; sample sizes not seen | opened (record page) |
| 5 | Gaia DR4 Publication Suite (December 2026): six manuscripts | R. Kadlec | https://doi.org/10.5281/zenodo.24803018 | 2026-12-03 | Bundle of six short notes; one reports that a DR3 quasar proper-motion hint does not reappear in 66-month DR4; others on TESS eclipsing binaries and a DR4 stellar acceleration | N = 20,245 (pre-cut sensitivity check, quasar note); no Galactic, wide-binary or solar-acceleration result seen | opened (record page) |
| 6 | Preregistration: wide binaries in Gaia DR4 as a test of the 4D-fall model r7f (frozen r17) | J. Maggio | https://doi.org/10.5281/zenodo.24718433 | 2026-12-01 | Pre-release frozen wide-binary test design; no DR4 result | none | metadata only |
| 7 | RID Programme: Pre-Committed Falsification Conditions (Version-Locked Record), v4 | R. Fernandez | https://doi.org/10.5281/zenodo.24777984 | 2026-12-03 (v4) | States falsification conditions for the DR4 wide-binary test, written without a DR4 wide-binary result | none | metadata only |
| 8 | Light Stands Still in Time, Matter Is a Clock (V8): ... the Gaia DR4 Protocol | A. F. Arapoglu | https://doi.org/10.5281/zenodo.24806222 | 2026-12-04 | DR4 analysis protocol and synthetic checks; files embargoed to 2027-03-15; no DR4 result described | none | metadata only |
| 9 | Our own wide-binary test of F61 on Gaia DR4: method sealed before the data | J. Rodarte | Zenodo (seen via an aggregator link, https://globalresearchspace.com/space?star=W7241626063) | not seen | Pre-data method; snippet states a predicted boost of 1 | none | title only, not opened |
| 10 | Wide Binary Gravity Test: Detectability and Impact of Triple System Contamination | P. Shepherd, W. Sutherland, C. Pittordis | arXiv 2612.01848 | 2026-12-01 | Models triple detectability; about 6 % of triples stay undetectable; estimates about 18 % triples in a Pittordis et al. 2025 final sample and about 10 % in a Hernandez 2023-type sample; triples mimic a low-acceleration boost while matching Newton at high acceleration | percentages only; no DR4 data in abstract | opened (abstract) |
| 11 | Gaia DR4: Classical pulsating stars, a gold mine for exploring the Milky Way in Space and Time | Gaia Collaboration, G. Clementini, A. Garofalo, V. Ripepi et al. | arXiv 2612.03531 | 2026-12-02 | Distances and 3D/6D maps of RR Lyrae, Cepheids and Miras; halo substructure, spiral arms, warp, bar; a fast-rotating metal-rich RR Lyrae disc population; no rotation curve, halo slope or dark-matter number in the abstract | 221,013 RR Lyrae, 4,154 classical Cepheids, 5,992 Miras with positions and velocities | opened (abstract) |
| 12 | Gaia DR4: The bottom of the main sequence | Gaia Collaboration, L. M. Sarro et al. | arXiv 2612.03434 | 2026-12-02 | Faint main-sequence catalogue (GBMS) with binary and higher-order multiple flags | 426,179 high-confidence binary candidates; 240,818 high-confidence higher-order multiple candidates | listing |
| 13 | Gaia DR4: The multiplicity of massive and intermediate-mass stars | Gaia Collaboration | arXiv 2612.04293 | 2026-12-02 | Multiplicity of massive and intermediate-mass stars | not seen | title only, not opened |
| 14 | Gaia DR4: Spectroscopic characterisation of astrometric binaries via a line integral analysis of Gaia RVS spectra | D. Bashi, T. Mazeh, S. Faigler et al. | arXiv 2612.02782 | 2026-12-01 | RV semi-amplitudes and systemic velocities for astrometric binaries, incl. dark-companion candidates | over 500 thousand sources | listing |
| 15 | Gaia DR4: Astrometric orbit determination for exoplanet discovery | J. Sahlmann et al. | arXiv 2612.02820 | 2026-12-01 | DR4 exoplanet orbit pipeline, mostly single-Keplerian, a few triple solutions | 150,830 orbit solutions; about 1 % exoplanet-compatible | listing |
| 16 | Gaia DR4: Dormant black holes discovered in binaries | Gaia Collaboration, T. Mazeh et al. | arXiv 2612.04279 | 2026-12-02 | Binaries with massive unseen companions | 26 high-confidence BH binaries (23 new) | listing |
| 17 | Conservative dark-companion mass limits from partial astrometric orbits: a calibrated search strategy for Gaia DR4 | D. Cetin | arXiv 2612.02630 | 2026-12-01 | Method for lower mass limits on unseen companions from partial astrometric orbits; validated in simulation | Gaia BH3 test: M2 > 30.8 Msun (published 32.7) | listing |
| 18 | Gaia DR4: Statistical parameters for radial velocity, line broadening, and RVS magnitude time series | A. Lobel et al. | arXiv 2612.02866 | 2026-12-01 | Source-level RV time-series statistics to separate RV-constant from RV-variable stars | 47 parameters plus two outlier flags | listing |
| 19 | Gaia DR4: Star clusters: Detection, dynamics, and stellar variability | Gaia Collaboration, A. Castro-Ginard et al. | arXiv 2612.03738 | 2026-12-02 | New clusters and refined memberships and kinematics | 50 anticentre clusters (11 first reported); DR4 cluster proper motions about 3x more concentrated than DR3 | listing |
| 20 | A Dynamical Origin of Radial Acceleration Relations | S. Sengupta | arXiv 2612.03078 | 2026-12-01 | Attributes the galactic radial acceleration relation to anisotropic stresses, with no universal acceleration scale; no Gaia data | none | listing |
| 21 | A bound on the nanohertz gravitational-wave background from Gaia DR3 quasar proper motions, and a forecast for DR4 (v2) | C. Contaldi, G. Mentasti | arXiv 2612.00258 | v1 2026-11-30, v2 2026-12-02 | GW-background limit from DR3 quasar proper motions and a DR4 forecast; no solar acceleration value in abstract | about 1.3 million quasars | listing |
| 22 | Untangling binary star systems with single-epoch APOGEE spectra | R. Seeburger, A. K. Saydjari, H.-W. Rix et al. | arXiv 2612.04310 | 2026-12-02 | Flux ratios and temperatures for Gaia non-single stars from APOGEE visit spectra | about 60,000 visit spectra; about 15 % of astrometric-binary visits flagged double-lined | listing |
| 23 | Formation and evolution of the Gaia wide binaries | Thulasidharan et al. | arXiv 2611.41649 | 2026-11-30 | Pre-release; content not seen | not seen | title only, not opened |
| 24 | Gaia DR4: Global Patterns in the Quasar Proper Motions | Gaia Collaboration (authors not seen) | ESA DR4 papers list, https://www.cosmos.esa.int/en/web/gaia/dr4-papers (marked available via ESA SharePoint; no arXiv id found) | release | Not opened; the title suggests the DR4 quasar proper-motion pattern, which is where a solar-acceleration (glide) value would sit, but no number was seen | not seen | title only, not opened |
| 25 | Gaia DR4: Astrometric binaries; Single-lined spectroscopic binaries and multiple systems; Exploring the Brown-Dwarf Desert and the Architectures of Multiple Systems | Gaia Collaboration / DPAC | ESA DR4 papers list (available via SharePoint / A&A) | release | Catalogue papers for the multiple-star tables | not seen | title only, not opened |
| 26 | Figures and tables related to the Gaia DR4 Nearest Stars Dynamics catalogue | Gaia Collaboration | https://doi.org/10.5281/zenodo.23489011 | 2026-12-02 | Supporting material for arXiv 2612.03619 | 359 stars within 10 pc, 28 binaries, 2 triples, photocentre orbits for 201 single stars | metadata only |
| 27 | Update to DR4LIT2: Gaia DR4: Mass-luminosity relation | Gaia Collaboration, C. Babusiaux et al. | arXiv 2612.03650 | 2026-12-02 | Dynamical masses from NSS and resolved pairs constrain the mass-luminosity relation | 637 stars; over 200 SB2 systems, about 100 resolved pairs | listing |

ESA list status worth noting: "Gaia Celestial Reference Frame 4", "Properties and validation of the radial velocities"
and "Identification and resolution of close source pairs" are listed as expected in 2027.

Searched and found nothing post-release: a DR4 Milky Way rotation or circular-velocity curve, a DR4 outer-curve decline,
a DR4 local dark-matter density or K_z, DR4 Oort constants, a DR4 Cepheid or RR Lyrae rotation curve (Ou, Eilers, Jiao,
Wang, Poder, Koop), a DR4 Oort-cloud or comet external-field study, a DR4 wide-binary paper by Chae, Hernandez, Banik,
Pittordis and Sutherland, El-Badry or Cookson, a DR4 paper using epoch astrometry to find unseen companions in wide
binaries, and any arXiv DR4 paper reporting a modified-gravity or halo-prediction test.

## 2. Overlap with the 17 DR4FIRST1 measurements

YES = a public posting reports a comparable DR4 measurement; it says nothing about agreement. None of the counterparts
below is peer reviewed; items 1 and 3 are Zenodo records by individual authors.

| lane | what | comparable published DR4 measurement |
|---|---|---|
| QAC1 | Sun's acceleration from the DR4 quasar glide | UNCLEAR: ESA list shows "Global Patterns in the Quasar Proper Motions" as available (item 24), not opened, no number seen; Gaia-CRF4 paper expected 2027 |
| KZD1 | vertical force K_z | NONE FOUND |
| OCR1 | RR Lyrae outer halo slope, Cepheid disc curve | UNCLEAR: arXiv 2612.03531 builds 6D maps of the same tracer classes (221,013 RRL, 4,154 Cepheids) but its abstract gives no curve or slope; full text not read |
| BMS1 | DR4 binary mass scale; nss_multiplicity veto | UNCLEAR: arXiv 2612.03650 (mass-luminosity from NSS and resolved pairs) is a DR4 mass calibration but not a wide-binary mass scale; no veto study found |
| RPC1 | Newtonian control on resolved close pairs | NONE FOUND |
| DR4UG1 | one combined gamma with an empirical error | UNCLEAR: Zenodo 24791930 scores DR4 wide binaries against Newton (Delta logL), not a gamma; the social-media analysis (section 3) quotes a gamma but is not a publication |
| DR4ML1 | mass scale by mass class | NONE FOUND |
| WMC1 | DR4 mass calibration vs the low-mass excess | UNCLEAR: arXiv 2612.03650 is DR4's own mass-luminosity calibration; no comparison with a wide-binary excess found |
| DR4UX2 | far pool 30-100 kAU, chance-alignment cut | NONE FOUND |
| DR4SC1 | scatter of gamma-hat between sub-samples | NONE FOUND |
| DR4NF1 | shell near and far halves | NONE FOUND |
| DR4AN2 | frame-consistent direction split | YES: Zenodo 24797495 (orientation statistic D on 1,223 pairs inside 250 pc) and Zenodo 24791930 (direction dipole in four separation bands) |
| DR4EST1 | anatomy of gamma-hat and r_b | NONE FOUND |
| DR4KN1 | acceleration vs orbital-speed scaling | NONE FOUND |
| DR4RV1 | radial-velocity check of the offset | NONE FOUND |
| DR4VAR1 | registration's sample variants | NONE FOUND |
| TWV1 | veto variants: 19 multiple-star tables, RUWE, IPD | UNCLEAR: only the social-media analysis (section 3); no paper or record found |

Related but outside the 17: Zenodo 24764616 (DR4 parallax zero point with wide binaries as one benchmark) bears on the
parallax inputs of every wide-binary lane.

## 3. The public wide-binary analysis (the one TWV1 tests) and follow-ups

Identification from the lane's own files (`closure_2026_12_02/TWV1_hidden_triple_veto_variant/FROZEN_CRITERIA.md`
section 0 and `AMENDMENT_A1.md` section 0): a day-one DR4 analysis posted on social media, stated by its author to be
AI-assisted and preliminary; DR3-style cuts gave about 1.15 on 1,367 pairs; a veto from 7 DR4 multiple-star tables left
1,554 pairs at about 0.99 +- 0.04, with 4,819 rejected pairs said to trace a rising curve. In a reply (A1) the author
said the 7 tables cut only 11.4 %, named them (nss_two_body_orbit, nss_acceleration_astro, rvs_two_body_orbit,
nss_multiple_orbits, nss_non_linear_spectro, resolved pairs beyond 4.05 arcsec, vari_eclipsing_binary), and said the rest
came from stacked cuts (gbms_multiples m >= 3 with third-neighbour isolation, RUWE < 1.15, RV checks, a CMD cut, and
ipd_gof_harmonic_amplitude < 0.15), leaving 3,988 pairs. The lane's files do not record the author's name, the platform
or a URL, and the code and catalogue were not public when the lane was written.

Search result: the posting itself could not be found by generic search (queries 4, 8, 12, 13); search engines did not
index any social-media thread on DR4 wide binaries at scan time. No revised version, paper, preprint, code release or
reply by another group was found. Status: NOT LOCATED; no follow-up found. The only other DR4 wide-binary result
postings found are Zenodo 24791930 and 24797495 (section 1), which do not refer to it as far as the record pages show.

## 4. Could not check

- The Friday 4 December 2026 arXiv listing (not served at scan time); anything announced in it.
- ADS (needs a token or a JavaScript interface); not queried.
- Social-media platforms directly (X, Bluesky, Mastodon, Reddit); only general web search was used, which indexed none.
- ESA SharePoint-hosted DR4 papers, including "Global Patterns in the Quasar Proper Motions", "Astrometric binaries" and
  "Single-lined spectroscopic binaries and multiple systems" (not opened).
- The tails of the astro-ph.SR (last 130k characters), astro-ph.CO (last 27k) and gr-qc (last 71k) listing pages, and
  arXiv "Gaia DR4" search results beyond about entry 58 of 147 (DR4LIT2 read the first 50).
- Full texts of every item; all items are abstract, listing or record-page level.
- Zenodo searches beyond the first part of the MOND / Oort / low-acceleration query, and the Gaia DR4 general query
  (rate-limited, HTTP 400).
- Authors' personal pages and group blogs.
