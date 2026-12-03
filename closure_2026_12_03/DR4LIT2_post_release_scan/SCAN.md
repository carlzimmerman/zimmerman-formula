PROVISIONAL web scan, information only; no number here has been checked against a primary data file.

# DR4LIT2: post-release literature scan (Gaia DR4 wide binaries, low-acceleration gravity, Milky Way rotation curve)

Scan date: 2026-12-03 (one day after the Gaia DR4 release of 2026-12-02).

Every number below came to me through a web page summariser (WebFetch / WebSearch), not from my own reading of the PDF or a table. All numbers are therefore PROVISIONAL. The ones that were reported as direct quotations from the page text are marked (quoted by summariser); none has been checked against a primary file. Nothing here changes any registered word, criterion or adopted rule.

## 1. Post-release DR4 results (2026-12-02 onward)

**Result: none found.** I found no paper, preprint, note, abstract or public analysis that uses Gaia DR4 to test gravity with wide binaries, to test Newton or MOND at low accelerations, or to measure the Milky Way rotation curve.

What does exist:

- **Gaia Collaboration release papers (arXiv 2612.02xxx to 2612.04xxx, submitted 1-2 Dec 2026).** About 50 DR4 papers checked by title in arXiv's "Gaia DR4" listing (newest first). None is about wide binaries, gravity tests or the Milky Way rotation curve. The closest are 2612.04025 (Magellanic Clouds to M31 and M33, which derives rotation curves of M31 and M33, not of the Milky Way), 2612.03619 (dynamics of the nearest stars), 2612.03650 (mass-luminosity relation from resolved pairs and NSS orbits), and 2612.03621 (gravitational-wave background from astrometric systematics). Listing: https://arxiv.org/search/?query=%22Gaia+DR4%22&searchtype=all&order=-announced_date_first
- **Pre-registered DR4 wide-binary protocols by other people (frozen before the data, no results seen):**
  - Boufourou, arXiv 2608.24556 (25 Aug 2026), protocol on Zenodo 10.5281/zenodo.22073431; https://arxiv.org/abs/2608.24556 (details in section 2).
  - "SEAL_gaia" pre-registration on Zenodo record 24387401 (scores whether DR4 narrows the spread between readings); https://zenodo.org/records/24387401 (not opened, title only).
  - A frozen 120-variant DR4 plan in a public GitHub pull request (derek/transit-trials #284); https://github.com/derek/transit-trials/pull/284 (not opened, title only).
  - A Zenodo prediction note for DR4 wide binaries under a "minimum-jump law", reported to predict velocities 20 % above Newtonian (seen only in a search snippet; PROVISIONAL).
  - A Hugging Face space titled "Gaia DR4 3D Nonlinear Gravity Explorer"; not opened, no result checked.
- An empty result one day after release is plausible: the DR4 Milky Way and Galactic-dynamics science papers appear not to be in the first wave.

## 2. Pre-DR4 (Gaia DR3 era) wide-binary literature

### (a) Offset or excess in the Newtonian regime at small separations, and how it was handled

- **Chae 2023, ApJ 952, 128, arXiv 2305.04613.** 26,615 pairs within 200 pc. The hidden-companion fraction f_multi is a free parameter tuned until the highest-acceleration bin (about 1e-8 m/s^2, roughly 0.2-2 kAU) shows **zero** difference from Newton; so any small-separation offset is absorbed by construction. Fitted f_multi = 0.43 or 0.41 for 80 pc samples, about 0.20 higher for 200 pc samples, called lower limits. Anomaly parameter delta = 0.034 +- 0.007 at g_N about 10^-8.91 m/s^2 and 0.109 +- 0.013 at 10^-10.15 m/s^2 (boost 1.43 +- 0.06 at the low end). Note: the anchor bin is where the project's flat excess sits, so Chae's method would hide such an excess inside f_multi. https://arxiv.org/abs/2305.04613 , https://ar5iv.labs.arxiv.org/html/2305.04613
- **Hernandez, Chae & Aguayo-Ortiz, critical review, arXiv 2312.03162 v3.** Reports that Hernandez et al. 2022 find agreement with Newton below 2 kAU without parameter fitting (423 pairs, isolation 0.5 pc, RUWE < 1.2 both stars, Gaia RVs required) and Hernandez et al. 2024 give gamma = 1.00 +- 0.1 for s < 2 kAU (574 pairs). Chae 2024a fits Newton at 200-1000 AU with f_multi = 0.0 for a "pure" subsample (about 10 % of the 2023 sample); after a code-bug fix f_multi is about 0.2-0.5 for subsamples. Pittordis & Sutherland 2023 (5-20 kAU) and Banik et al. 2024 (2-30 kAU) have no small-separation Newtonian check. No small-separation offset is reported in the strict samples, but their errors (about 10 %) are larger than a 4-8 % excess. https://arxiv.org/html/2312.03162v3
- **Banik et al. 2024, MNRAS 527, 4573, arXiv 2311.03436.** 8,611 pairs within 250 pc, 2-30 kAU. No free velocity scale; instead the close-binary fraction is free and comes out large: f_CB = 62.81 (-1.20, +1.05) %, line-of-sight contamination 1.94 (-0.27, +0.29) %, alpha_grav = -0.021 (+0.065, -0.045) (Newton preferred at about 19 sigma). Fixing f_CB = 30 % gives alpha_grav = 0.149 (+0.035, -0.048) with a much worse likelihood: the close-binary fraction and the gravity parameter trade off in practice even though no formal degeneracy is stated. Below 12 kAU every pixel favours Newton. https://arxiv.org/html/2311.03436v4 (Table 3, Sect. 4.2)
- **Cookson et al. 2026, MNRAS 547, stag342 ("quality framework ... no evidence for MOND").** About 1,421 pairs within about 130 pc, 1-30 kAU, RUWE < 1.25 and other cuts. The Newtonian reference line is drawn at median scaled velocity 0.489, but the authors say the **absolute level depends on eccentricity and other assumptions**, so they test the **shape** (flatness), not the level; the two innermost bins anchor the normalisation near 0.5. Hidden companions are expected to bias scaled velocities upward slightly. https://academic.oup.com/mnras/article/547/2/stag342/8497444
- **Pittordis, Sutherland & Shepherd 2025, OJAp, arXiv 2504.07569.** Mixture fit of binaries, triples (each with eccentricity laws), flybys and chance pairs; Newton fits better than MOND, but they say the triple population must be understood better before this is decisive. Fractions not seen on the abstract page. https://arxiv.org/abs/2504.07569
- **Boufourou 2026, arXiv 2608.24556 (estimator forensics).** Synthetic Newtonian catalogues with 20-30 % residual triples give gamma = 1.08-1.13 with a full-median estimator **even with a perfect eccentricity correction**; tail-truncated and mixture estimators give <= 1.04 and 1.00. On the Chae 2024 DR3 sample (81,088 pairs), 2-30 kAU: gamma = 1.045 [1.025, 1.068]; mixture fit gamma = 1.05 [1.04, 1.07] with f_trip = 0.15 (quoted by summariser). This is the closest published statement that unresolved triples alone can lift a median velocity statistic by about 8-13 % in a purely Newtonian population; it bears directly on a flat excess. https://arxiv.org/abs/2608.24556
- **Chae et al. 2026, arXiv 2601.21728 v4 (36 pairs with 3D velocities).** gamma = 1.60 (+0.24, -0.14) at low acceleration, but without two dominant systems Gamma (= log10 sqrt gamma) drops to 0.042 (+0.027, -0.024) below 10^-9.1 m/s^2. Not a Newtonian-regime normalisation check. https://arxiv.org/abs/2601.21728

### (b) Eccentricity distribution versus separation

- **Hwang, Ting & Zakamska 2022, MNRAS (doi 10.1093/mnras/stac675), arXiv 2111.01789, Table 1.** p(e) proportional to e^alpha, from the separation-velocity angle:
  - log s 1.50-2.00: alpha = 0.08 (+0.15, -0.13)
  - 2.00-2.25: 0.59 (+0.09, -0.10)
  - 2.25-2.50: 0.82 (+0.05, -0.04)
  - 2.50-2.75: 0.94 +- 0.04
  - 2.75-3.00: 1.20 +- 0.05
  - 3.00-3.50: 1.30 (+0.05, -0.06)
  - 3.50-4.00: 1.32 (+0.09, -0.08)
  - 4.00-4.50: 1.17 (+0.14, -0.15)
  Uniform near 100 AU, thermal near 10^2.7 AU (about 500 AU), superthermal (about 1.2-1.3) above 1 kAU; simulations suggest the >10^3.5 AU value may be overestimated, truer near 1.2. A brighter sample (more unresolved companions) gives alpha = 0.75 +- 0.11 vs 1.01 +- 0.05 for a fainter one. https://ar5iv.labs.arxiv.org/html/2111.01789
  - Relevance: across the project's close band (300-2,000 AU) alpha changes from about 0.8 to 1.3, so a single alpha applied there, or a mismatch in alpha between close and wide bins, shifts the expected velocity level.
- **Chae 2023:** uses per-binary eccentricity estimates where available and the Hwang curve (rising to about 1.3 by 1 kAU, then flat) as the population law.
- **Banik et al. 2024:** single eccentricity index (called gamma in that paper, not gravity) fitted at 2.04 (-0.19, +0.27), well above Hwang; with a Hwang-like prior 1.32 +- 0.09 it becomes 1.47 (+0.08, -0.07) and alpha_grav = 0.024 (+0.042, -0.054). The critical review calls the free fit inconsistent with Hwang.
- **Cookson et al. 2026:** assume the eccentricity law and companion incidence do not change with separation.

### (c) Fraction of wide-binary components that are unresolved close binaries

- Chae 2023: f_multi 0.41-0.43 (80 pc), about +0.2 at 200 pc, lower limits; literature range quoted 0.25 < f_multi < 0.47 and 0.3-0.5.
- Banik et al. 2024: f_CB about 63 % (MCMC) or 66-70 % (gradient ascent), which the critical review notes exceeds direct estimates below 50 %.
- Hwang et al. 2022: about half of wide binaries may be hierarchical triples, but only 20-30 % of pairs at 10^4 AU have inner orbits wide enough to disturb the measured proper motions.
- Boufourou 2026: f_trip = 0.15 from the mixture fit, consistent with an independent 0.17 (source of 0.17 not seen).
- Shariat, El-Badry & Naoz, arXiv 2506.16513: for 1 solar-mass primaries within 100 pc, about 15 % are in wide binaries and about 7 % in resolved triples (lower limits, most systems unresolved). https://arxiv.org/html/2506.16513v2 (snippet only)
- Nagarajan & El-Badry 2024, arXiv 2407.16760: 14,791 wide pairs with one component carrying a Gaia astrometric orbit or acceleration solution (inner orbits about 1 AU); a count, not a fraction. https://arxiv.org/html/2407.16760v2 (snippet only)

## 3. Gaia DR4 documentation on relevant systematics

- **Known issues page (all dated 2 Dec 2026), https://www.cosmos.esa.int/web/gaia/dr4-known-issues**
  - Issue 14: for "secondary" sources of the source-environment (SEAPipe) analysis, formal parallax and proper-motion errors are strongly correlated with those of the primary around the same parent source and are underestimated; solutions valid, formal errors not trustworthy. This is the only correlated-error statement found; it concerns very close (blended) neighbours, not 1-30 arcsec pairs.
  - Issue 1: 118,920 duplicate pairs closer than 120 mas remain in gaia_source.
  - Issue 2: some binary solution types (JerkColour, OrbitalPoorlyConstrained, AstroSpectroSB2) published with no parallax or proper motion.
  - Issue 3: corrected parallaxes of some quasar and galaxy subsets biased negative, typically by 100 microarcsec or more, typically no more than 10-20 % of the random error.
  - Issues 19-21: nss_resolved_pair has always-zero secondary observation counts, 274 bright (G < 7) resolved pairs missing, and missing epoch flags for about 472 thousand pairs.
  - No issue mentions RUWE, ipd_frac_multi_peak or RV error calibration directly.
- **Catalogue validation, Fabricius et al., arXiv 2612.02792 (1 Dec 2026).** Tentative AGIS parallax bias about -60 microarcsec, to be subtracted; residual about 0.015 mas jump at G < 10.5 for very red stars; Hipparcos-Gaia bias after correction 0.063 +- 0.003 mas. Proper-motion uncertainties underestimated by about 1.3 (HST comparison in a globular cluster); AGIS parallax errors underestimated by up to about 10 %, more at faint magnitudes and high RUWE; NSS parallax errors underestimated by up to about 4. A wide-binary parallax test is mentioned (correction improves agreement except for red stars). No error inflation versus angular separation was found in the part read. https://arxiv.org/html/2612.02792
- **Release-paper list, https://www.cosmos.esa.int/en/web/gaia/dr4-papers.** "Astrometric processing of resolved pairs", "A tentative recipe for the parallax bias", "The astrometric solution" and "Astrometric binaries" are listed as available (not read). "Properties and validation of the radial velocities" and "Identification and resolution of close source pairs" are listed as expected in 2027, so the RV-error calibration and the close-pair resolution papers are not yet out.
- **DR4 content page, https://www.cosmos.esa.int/web/gaia/dr4.** Warns that a DR3 source may have zero, one or several DR4 counterparts (use dr3_neighbourhood); lists all_source_flags, nss_multiplicity and nss_resolved_pair.

Bearing on the flat 4-8 % excess (my reading, not a source's): an underestimated proper-motion error (factor about 1.3) inflates the observed velocity spread if errors are subtracted in quadrature or used in a likelihood, and its effect is largest where the orbital signal is small relative to the error (distant or wide pairs), not specially at 300-2,000 AU; unresolved companions (Hwang, Boufourou, Banik) and the alpha change across 300-2,000 AU (Hwang) are the published mechanisms that act at all separations.

## 4. Not found

- Any post-release DR4 wide-binary, low-acceleration or Milky Way rotation-curve result.
- A DR4 statement of correlated proper-motion errors for pairs at 1-30 arcsec, or an error inflation factor versus angular separation.
- DR4 radial-velocity error calibration (paper expected 2027).
- Any DR4 RUWE threshold recommendation.
- A published measurement, in the DR3 era, of an explicit small-separation velocity normalisation offset with its error: groups either calibrate it away (Chae: f_multi), fit it as a companion fraction (Banik, Pittordis), test only the shape (Cookson), or report agreement within about 10 % (Hernandez).
- Pittordis et al. 2025 triple fraction and the 0.17 independent triple fraction cited by Boufourou.

## 5. Search and page log (2026-12-03)

Searches:
1. "Gaia DR4 wide binaries gravity test December 2026" (extended)
2. "arXiv Gaia DR4 MOND low acceleration wide binary"
3. "Gaia DR4 Milky Way rotation curve paper 2026"
4. "\"DR4\" wide binaries Newtonian gravity test result Hernandez OR Chae OR Banik December 2026" (extended)
5. "fraction of wide binary components that are unresolved close binaries Gaia triples hierarchical fraction measured"
6. arXiv search: "Gaia DR4" (all fields, newest first; first 50 of 147 read)
7. arXiv search: "Gaia Data Release 4" resolved pairs
8. arXiv search: "Gaia Data Release 4" parallax bias
9. arXiv title search: "Gaia Data Release 4" catalogue validation

Pages read:
- https://www.cosmos.esa.int/en/web/gaia/dr4-papers
- https://www.cosmos.esa.int/web/gaia/dr4
- https://www.cosmos.esa.int/web/gaia/dr4-known-issues (twice)
- https://arxiv.org/html/2612.02792 (first 100k characters)
- https://arxiv.org/abs/2608.24556
- https://arxiv.org/abs/2305.04613 and https://ar5iv.labs.arxiv.org/html/2305.04613 (first 100k characters)
- https://arxiv.org/abs/2311.03436 and https://arxiv.org/html/2311.03436v4 (characters 0-200k)
- https://arxiv.org/abs/2111.01789 and https://ar5iv.labs.arxiv.org/html/2111.01789 (first 100k characters); the PDF fetch returned unreadable binary and was not used
- https://academic.oup.com/mnras/article/547/2/stag342/8497444 (first 100k characters)
- https://arxiv.org/html/2312.03162v3 (first 100k characters)
- https://arxiv.org/abs/2504.07569
- https://arxiv.org/abs/2601.21728
