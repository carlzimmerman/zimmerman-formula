**PROVISIONAL.** Every page here was read through a web page summariser (WebFetch / WebSearch). The summariser declined to
reproduce long abstracts word for word, so quotations are short fragments as it returned them. No PDF, data file or
tarball was opened. Every number is provisional until a person reads it in the source. Information only.

# DR4WBP1: prior art on the distance dependence of the wide-binary velocity excess

- Look-up time: 2026-12-04. Web reading only: arXiv abstract and HTML full-text pages, the arXiv search page, two Zenodo
  record pages and general web search. Queries used generic subject words and public identifiers only.
- Why: the record found, in Gaia DR4 wide binaries, an excess of relative velocity over Newtonian mock skies that rises
  smoothly with distance from the Sun at fixed internal acceleration. In DR4FA2's statistic it goes from about +0.015 at
  0-100 pc to about +0.12 at 300-500 pc. DR4TD1 found that an ordinary hidden-companion population with distance-dependent
  detection matches the wide-pair level at each distance but not the whole near-far difference, and that a straight-line
  extrapolation to zero distance gives +0.016 +- 0.014. This file collects what the literature already says before
  anything is written up.
- Each paper's result is given as its authors state it. Nothing here grades a paper or a gravity model, and nothing here
  confirms, supports, rules out or closes anything. Some paper titles contain such words; they are the authors' titles.
- "Read on the page" = the abstract page or HTML full text was read through the summariser. "Partly read" = only part
  of a long HTML page, or only a search-result summary of the paper, was read. "Not found" = no primary page was reached.

## A. Main wide-binary gravity tests with Gaia DR2 / EDR3 / DR3

Errors are given exactly as the summariser returned them from the page. "abs" = abstract page; "html" = arXiv HTML
full text (part).

| # | paper | data | sample, distance limit | statistic | headline as the authors state it | undetected close companions |
|---|---|---|---|---|---|---|
| A1 | Hernandez, Cookson, Cortés 2022, MNRAS (doi 10.1093/mnras/stab3038), arXiv 2107.14797 (abs) | EDR3 | 423 pairs "within 130 pc of the sun"; final mean RUWE 0.99 | Delta V vs projected separation s and total mass | Newtonian scaling for s < 0.009 pc; for s > 0.009 pc Delta V about 0.5 km/s, independent of s, Delta V ∝ M_b^(0.24 +- 0.21) | strict S/N cuts, random-association exclusion, CMD selection, good single-star fits (RUWE) |
| A2 | Hernandez 2023, MNRAS 525, 1401 (doi 10.1093/mnras/stad2306), arXiv 2304.07322 (abs + ar5iv html) | DR3 | 450 binaries, D < 125 pc (125-170 pc sample used as comparison); (S/N)_parallax > 100 | Delta V scalings vs s and mass | "A signal above Newtonian expectations has been observed when a ≲ 2a0"; Newtonian at high acceleration | RUWE < 1.2 ("will guarantee a sample relatively free of hidden tertiaries"), spectroscopic binary probabilities, RVs required, stars in more than one candidate pair removed, CMD cut, fastest 3 % per separation bin removed |
| A3 | Hernandez, Verteletskyi, Nasser, Aguayo-Ortiz 2023, MNRAS (accepted), arXiv 2309.10995 (abs) | DR3 | small clean samples (no distance cut in abstract) | G -> gamma G fit, split at r_2D = 0.01 pc | gamma = 1.000 +- 0.096 (r_2D < 0.01 pc); gamma = 1.5 +- 0.2 (r_2D > 0.01 pc), 2.6 sigma from 1 | clean-sample selection to avoid kinematic contaminants |
| A4 | Chae 2023, ApJ 952, 128, arXiv 2305.04613 (abs + html) | DR3 | 26,615 pairs within 200 pc (main); 4,077 / 3,170 within 80 pc (benchmark) | delta_obs-newt in g_N bins, Monte Carlo deprojection | delta_obs-newt = 0.034 +- 0.007 at g_N ≈ 10^-8.91 and 0.109 +- 0.013 at 10^-10.15 m s^-2; g_obs/g_pred = 1.43 +- 0.06; "10σ" | multiplicity fraction f_multi calibrated so that pairs at about 10^-8 m s^-2 match Newton; 0.65 / 0.61 (200 pc) and 0.43 / 0.41 (80 pc) |
| A5 | Chae 2024, ApJ 960, 114, arXiv 2309.10404 (abs) | DR3 | 2,463 "statistically pure" pairs (from 26,615 within 200 pc, per a search summary); 40 with precise RVs | gamma_g, stacked v_p profile | gamma_g = 1.49 (+0.21/-0.19) at ≲ 10^-10 m s^-2 (1.49 +- 0.07 general sample); gamma_vp = 1.20 +- 0.06 (stat) +- 0.05 (sys) for s ≳ 5 kau; 5.0 sigma profile deviation | strict astrometric and RV precision cuts; sample said to "naturally satisfy Newtonian dynamics without hidden close companions" at s ≲ 2 kau; hidden companions "self-calibrated" in the general sample |
| A6 | Chae 2024, ApJ (published version), arXiv 2402.05720 (abs) | DR3 | new sample of 6,389 pairs plus two others; "selected with accurate distances and radial velocities" (no cut stated) | Gamma in s/r_M bins | Gamma = 0.068 +- 0.015 (stat) -0.015/+0.024 (syst) for s/r_M ≳ 0.7; gamma_g = 1.37 (-0.09/+0.10) (stat) -0.09/+0.16 (syst); 5.8 sigma against Newton, chi2_nu = 9.4 (9.2 sigma in the largest sample), as the abstract states | samples differ in "implied fraction of hierarchical systems"; treatment not in abstract |
| A7 | Chae 2025, ApJ (to be published), arXiv 2502.09373 (abs) | DR3 | 312 isolated pairs with RV errors 168-380 m/s (no distance cut in abstract) | Bayesian 3D orbit modelling, Gamma | Gamma = 0.000 +- 0.011 (high g_N, 125 pairs); 0.085 +- 0.040 (35 pairs, MOND regime); 0.063 +- 0.015, gamma_g = 1.34 (+0.10/-0.08) (111 pairs) | not stated in abstract |
| A8 | Chae, Lee, Hernandez, Orlov, Lim, Turnshek, Lee 2026, submitted to ApJ, arXiv 2601.21728 v4 (5 Nov 2026) (abs + html) | DR3 + RVs + speckle | 36 pairs, d < 150 pc ("relatively nearby and thus have highest data qualities") | Gamma, Bayesian 3D | Gamma = 0.102 (+0.028/-0.021) below 10^-9.1; gamma = 1.60 (+0.24/-0.14); without the two dominant systems Gamma = 0.042 (+0.027/-0.024) | RUWE < 1.25, CMD cut, multi-epoch RVs, speckle non-detection, Hipparcos-Gaia proper-motion consistency |
| A9 | Chae and Yoon 2026, submitted, arXiv 2607.14450 (abs) | DR3 | not stated in abstract | acceleration-plane, v-tilde distribution, median v-tilde profile | authors state data-quality control or multiple-star model changes "cannot remove the low-acceleration gravitational anomaly" | models triples / higher-order systems; argues null results bypassed calibration of the multiple-star fraction on Newtonian-regime data |
| A10 | Hernandez and Kroupa 2025 (MNRAS accepted), arXiv 2410.17178 (abs) | DR3 (Cookson 2024 data) | Cookson 2024 sample | velocity-separation slope | with mean total mass 1.56 Msun in place of 2.0, slope inconsistent with Newton at 3.3 sigma | not in abstract |
| A11 | Hernandez, Chae, Aguayo-Ortiz 2024, MNRAS (accepted), arXiv 2312.03162 (abs) | review | - | - | argues two Newtonian-preferring studies share flaws in sample selection and statistical treatment | not in abstract |
| A12 | Pittordis and Sutherland 2023, OJAp, arXiv 2205.02846 (abs) | EDR3 | 73,159 candidates, d < 300 pc, G < 17 | relative projected velocity distribution vs separation; mixture of binaries, triples, flybys | "standard gravity is somewhat preferred over one specific implementation of MOND" (no errors in abstract) | triple population modelled; tail "may well be caused by hierarchical triple systems with an unresolved or unseen third star" |
| A13 | Banik, Pittordis, Sutherland, Famaey, Ibata, Mieske, Zhao 2024, MNRAS 527, 4573 (abs + html) arXiv 2311.03436 | DR3 | 8,611 pairs within 250 pc (parallax > 4 mas), 2-30 kAU | alpha_grav (0 Newton, 1 MOND), MCMC | Newton preferred at 19 sigma; alpha_grav = -0.021 (+0.065/-0.045), 16 sigma from MOND (alpha_grav = 1), as the abstract states | undetected close binaries modelled: f_CB = 62.81 (+1.05/-1.20) %, "63±1%"; goodness-of-fit cut from astrometric_chi2_al (no RUWE cut named) |
| A14 | Cookson 2024, MNRAS (doi 10.1093/mnras/stae1820), arXiv 2408.13618 (abs) | DR3 | within 130 pc | selection-criteria comparison | relaxing the initial criteria with strict later filtering gives "the complete elimination of any apparent non-Newtonian motion" within 0.5 pc separation | remaining anomaly attributed to faint companions or flyby stars |
| A15 | Pittordis, Sutherland, Shepherd 2025, OJAp 8, 109 (doi 10.33232/001c.142887), arXiv 2504.07569 v2 (abs + html) | DR3 + FLAME masses | 23,223 candidates, d < 300 pc | v-tilde histogram mixture fit | Delta chi2 (MOND - Newton) = 280 (base), about 205 after rescaling; variants 264-284 | updated cuts against undetected third stars; fitted f_trip = 0.185 (Newton base), 0.155 (MOND base), no errors given |
| A16 | Cookson, Banik, El-Badry, Sutherland, Penoyre, Pittordis, Clarke 2026, MNRAS 547, stag342, arXiv 2602.24035 (abs + html) | DR3 | 1,421 pairs (1,216 with ipd filter), d < 130 pc, 1-30 kAU | scaled relative velocity distribution | Newton "up to 1500x more likely than MOND" (cleanest sample) | RUWE < 1.25, ipd_frac_multi_peak = 0, degrouping, HR-diagram filter |
| A17 | Saglia, Pasquini, Patat et al. 2025, A&A 699, A151, arXiv 2506.05049 (abs) | Gaia + HARPS RVs | 44 pairs observed, 32 kept, s up to 14 kAU | 3D velocities, orbit solutions | orbit solutions for all but one; no obvious trend with separation or acceleration | 27 % of the 44 showed multiplicity or were unsuitable |
| A18 | Pasquini, Saglia, Patat et al. 2026, arXiv 2602.04661 (abs) | ESPRESSO RVs | 26 pairs with s > 13,000 AU | bound-orbit fits | 14 removed (12 for RV variability); 9 of 12 fit bound orbits, 3 do not | repeated RVs; "utmost caution must be applied when studying wide binaries as isolated systems" |
| A19 | Boufourou 2026, arXiv 2608.24556 (abs) | DR3 (Chae 2024 sample, 81,088 pairs) + mocks | 2-30 kau | calibrated estimators, mixture fit | gamma = 1.045 [1.025, 1.068]; mixture gamma = 1.05 [1.04, 1.07] with f_trip = 0.15; full-median estimator gives 1.08-1.13 on Newtonian mocks with 20-30 % triples | triples modelled; DR4 protocol pre-registered |
| A20 | Gaia DR2 tests (Pittordis and Sutherland 2019; Hernandez et al. 2019) | DR2 | - | - | not opened | NOT FOUND (no page reached) |

## B. Distance dependence of the signal or of its contamination

### B1. Papers that restrict to a nearby sample and say why

- **Hernandez 2023 (A2), ar5iv full text.** Main sample D < 125 pc, with a 125-170 pc comparison sample. Quotations as
  returned: "kinematic contaminants necessarily grow in importance as the mean distance of the binaries considered
  increases"; "a combination of noisier data, and a greater probability of kinematic contamination render wide binary
  samples with mean distances even 64% larger than 125pc, inadequate". The 125-170 pc sample shows no clear Delta V vs
  mass scaling (alpha = 0.089 +- 0.21, r = 0.21 for s < 0.01 pc), which the paper attributes to noisier data and likely
  contamination. Cookson et al. 2026 describe this paper as finding "many more WBs with anomalous kinematics identified
  when requiring dh<175 pc compared to a stricter limit of dh<125 pc" (quoted from Cookson et al.; not read in Hernandez's
  own text). Status: READ ON THE PAGE (abstract and ar5iv HTML).
- **Chae 2023 (A4), arXiv HTML.** Reason for 200 pc: "The distance limit of 200 pc insures that two stars are separated
  more than 1 arcsec". The inner semi-major axis range of hidden companions is tied to distance ("0.01<a_in<(d_M/pc)
  au"). **Near-far split at fixed acceleration bins (Table 2):** within 80 pc (clean) f_multi = 0.43, delta = 0.030 +-
  0.019 at x0 = -9.0 and 0.088 +- 0.034 at x0 = -10.3 (g_obs/g_pred 1.10 and 1.33 (+0.16/-0.14)); within 200 pc (clean)
  f_multi = 0.65, delta = 0.034 +- 0.007 and 0.109 +- 0.013 (1.12 and 1.43 +- 0.06). Strict samples: 80 pc f_multi 0.41,
  0.028 +- 0.023 / 0.092 +- 0.036; 200 pc f_multi 0.61, 0.028 +- 0.008 / 0.096 +- 0.014. The text says the 200 pc results
  are "consistent with those for the benchmark samples", and on the higher calibrated f_multi at 200 pc: "Thus, there are
  more unresolved hidden companions at larger distances." Status: READ ON THE PAGE (abstract and both HTML parts).
- **Cookson et al. 2026 (A16), arXiv HTML (first two-thirds).** Adopts Cookson 2024's 130 pc. Quotations as returned:
  "It is possible that CBs could contaminate the sample if going further out"; "It is more difficult to identify a faint
  CB companion at a larger heliocentric distance"; distant close binaries are harder to detect "because they become
  fainter and have a smaller angular separation". **Distance-limit test (Section 7.3, Fig. 12):** at d_h < 150 pc without
  the ipd filter "MOND is now 12× more likely than Newton" (caption: "we can get a fake MOND signal if we extend our
  sample out to 150 pc"); at 150 pc with ipd_frac_multi_peak = 0, Newton is 88x more likely; at 130 pc with the filter,
  1500x. Recommended limit: 150 pc with an ipd_frac_multi_peak filter; Banik et al.'s 250 pc called "much higher than our
  recommended limit". Status: PARTLY READ (characters 0-200,000 of 291,565).
- **Chae et al. 2026 (A8), arXiv HTML.** d < 150 pc: "relatively nearby and thus have highest data qualities". Compares
  the share of pairs above an escape-like velocity, P(v-tilde > 1.4): 0.053 in its d < 150 pc basic-cut sample, 0.075 in
  a comparable 150 pc literature sample, 0.108 in the full 300 pc literature sample, and concludes "our basic-cut sample
  contains a smaller fraction of systems with hidden tertiaries". A cited triple-fraction estimate for a higher-quality
  sample within 150 pc is 0.03 +- 0.03. Status: PARTLY READ (characters 0-100,000 of 160,621).
- **Shepherd, Sutherland, Pittordis 2026, arXiv 2612.01848 (HTML).** On Hernandez 2023: "Hence the author confined his
  main sample to a heliocentric distance of 125 pc"; "The smaller distance limit means that inner orbit angular
  separations are larger". Their simulated triples at 125 pc show "wider RUWE ... and faint companions ...
  detectability regions" than at 300 pc, attributed to "the closer 125 pc vs 300 pc sample distance limit", and "RUWE
  detection success is 15 - 20% higher". About 6 % of triples stay undetectable; about 18 % triples estimated in the
  Pittordis et al. 2025 final sample and about 10 % in a Hernandez 2023-type sample. Status: PARTLY READ (characters
  0-100,000 of 132,294).
- **Banik et al. 2024 (A13), arXiv HTML (characters 0-300,000 of 389,499).** No reason given for 250 pc; no split by
  distance; contamination checked by projected separation (P_tail, "no discernible trend"). Line-of-sight contamination
  said to matter "only at large separation". Status: PARTLY READ.
- **Pittordis et al. 2025 (A15), arXiv HTML (0-100,000 of 116,168).** No test or split by distance; transverse-velocity
  errors: "the trend with distance is clear"; simulated triples drawn out to 300 pc. Status: PARTLY READ.

### B2. How detectability of an unresolved companion falls with distance

- **Belokurov, Penoyre, Oh et al. 2020, MNRAS (doi 10.1093/mnras/staa1522), arXiv 2003.05467 (abs).** RUWE converted to a
  centroid wobble whose amplitude, "if scaled by the source distance, is proportional to the physical separation between
  companions"; "unresolved hierarchical triples inflate the relative velocity signal in wide binaries". Status: READ ON
  THE PAGE.
- **El-Badry 2024 review "Gaia's binary star renaissance", arXiv 2403.12146 (HTML, first 100,000 of 211,565).** Quotations
  as returned: RUWE "leads to increased sensitivity at close distances"; "As of Gaia DR3, ruwe is thus most sensitive to
  binaries that are nearby"; "many – indeed, most – binaries will escape detection via ruwe"; "for solar-type stars at a
  distance of ≈100 pc, at least half of all close companions are too faint to detect photometrically" (citing Riddle et
  al. 2015 and Tokovinin 2023a); "cuts on ruwe and related factors will be insensitive to companions with separations
  ranging from 5-25 au"; "Unrecognized triples and higher-order multiples generically increase the apparent velocity
  differences of wide binaries". Status: PARTLY READ.
- **Manchanda, Sutherland, Pittordis 2023, OJAp, arXiv 2210.07781 (abs + HTML).** Simulated triples at distances drawn
  from a <= 300 pc sample (median 180 pc); Gaia astrometric criterion "2 f_pb a_inn / d ≥ 500 μas" puts distance in
  through d; "typically 90% of the triple systems in the key regions of parameter space are detectable" (with all
  methods); a brown-dwarf "dead zone" at about 25-100 AU. No detectability-vs-distance result is stated. Status: READ ON
  THE PAGE.
- **Clarke 2020, MNRAS (doi 10.1093/mnrasl/slz161), arXiv 1910.10256 (abs).** DR2 relative proper-motion tail
  "explicable in terms of a population of hidden triples"; no distance statement. A search summary attributes a triple
  fraction of about 50 % to this paper (not on the abstract page). Status: READ ON THE PAGE.
- **El-Badry, Rix, Heintz 2021, MNRAS (doi 10.1093/mnras/stab323), arXiv 2101.05282 (abs).** 1.3 (1.1) million pairs at
  > 90 % (> 99 %) bound probability within about 1 kpc; chance-alignment rate estimated empirically "as a function of
  observables". The abstract does not say how it depends on distance. Status: PARTLY READ (abstract only).
- Penoyre et al. (local unit weight error, LUWE, for distant sources): seen only in a search summary ("Distant objects
  (further than 100 pc) can show disproportionate values of RUWE"). Status: NOT FOUND (no primary page reached).

## C. Measured multiplicity facts

| # | paper | sample | numbers as stated | dependence on separation / mass | status |
|---|---|---|---|---|---|
| C1 | Raghavan et al. 2010, ApJS (doi 10.1088/0067-0049/190/1/1), arXiv 1007.0414 (abs) | 454 solar-type stars, parallax > 40 mas | single 56 % +- 2 %, double 33 % +- 2 %, triple 8 % +- 1 %, higher 3 % +- 1 % | - | READ ON THE PAGE |
| C2 | Tokovinin 2014, AJ 147, 87, arXiv 1401.6827 (abs) | 4,847 F/G dwarfs (distance-limited; limit not in abstract) | binary fraction 0.46; hierarchies with >= 3 components 0.13 +- 0.01; 1:2:3:4:5 components 54:33:8:4:1 | subsystems in secondaries almost as common as in primaries; 2+2 about 4 % | READ ON THE PAGE |
| C3 | Riddle, Tokovinin, Mason et al. 2015, ApJ 799, 4, arXiv 1411.0682 (abs) | 595 systems, 695 components (Robo-AO) | 39 of 214 secondaries have subsystems; secondary-subsystem frequency 0.12 +- 0.03 (P 10^3.5-10^5 d), same as for primaries; 71 of 241 close binaries have outer companions; tertiary frequency 0.16 +- 0.03 vs 0.09 for all targets at 10^6-10^7.5 d | "Half of the secondary pairs belong to quadruple systems"; tertiary enhancement only at wide outer separations. A search snippet quotes "at least half of those wide binaries are in fact triple or higher-order multiples" (not on the abstract page) | READ ON THE PAGE |
| C4 | Law, Dhital, Kraus, Stassun, West 2010, ApJ 720, 1727, arXiv 1007.3735 | 36 wide M-dwarf pairs, about 600-6500 AU (AO) | bias-corrected high-order fraction 45 % (+18 %/-16 %); quadruples < 5 % | about 21 % up to 2000 AU vs about 77 % above 4000 AU (2 sigma) | PARTLY READ (search summary; abstract page not opened) |
| C5 | Tokovinin 2023, AJ 165, arXiv 2303.17620 (abs) | 8,000 candidate hierarchies from wide pairs within 100 pc with excess astrometric noise; 1,243 observed by speckle | 503 new inner pairs resolved (0.03-1 arcsec); 2,754 known hierarchies, about 22 % complete above 0.5 Msun; about 10,000 expected within 100 pc above 0.5 Msun | the El-Badry review quotes "a trend of increasingly unequal mass ratios at wider separations" | READ ON THE PAGE |
| C6 | SOAR speckle reports (arXiv 2405.10071, 2605.01487) | 1,200 wide pairs within 100 pc with Gaia signs of inner subsystems | "about half" resolved; the rest likely beyond the speckle limit | ruwe and ipd_frac_multi_peak "hinted at their presence" | PARTLY READ (search snippets only) |
| C7 | Hartman, van Belle, Lépine, Everett, Medan 2025, arXiv 2506.07499 (abs) | nearby low-mass wide pairs (NESSI speckle) | higher-order fraction 42.0 % +- 10.9 %; 62.0 % +- 14.2 % with Gaia-indicated companions | - | READ ON THE PAGE |
| C8 | Shariat, El-Badry, Naoz 2025, PASP (doi 10.1088/1538-3873/adfb30), arXiv 2506.16513 (abs) | about 10,000 resolved triples within 500 pc, 10-50,000 au | triple fraction about 5 % at ≲ 0.5 Msun to about 35 % at 2 Msun (resolved, completeness-corrected) | rises with primary mass | READ ON THE PAGE |
| C9 | Moe and Di Stefano 2017, ApJS (doi 10.3847/1538-4365/aa6fb6), arXiv 1606.05347 (abs) | compilation | companions (q > 0.1, log P < 8) per primary: 0.50 +- 0.04 (solar-type), 2.1 +- 0.3 (O-type); no triple fraction in abstract | rises with primary mass | READ ON THE PAGE |
| C10 | Follow-up of gravity-test samples themselves: Saglia et al. 2025 (A17: 27 % of 44 HARPS pairs multiple or unsuitable); Pasquini et al. 2026 (A18: 12 of 26 ESPRESSO pairs removed for RV variability); Chae et al. 2026 (A8: speckle, multi-epoch RV) | - | as in table A | - | READ ON THE PAGE |
| C11 | Fitted (not measured) companion fractions in the tests: Chae 2023 f_multi 0.43 (80 pc) / 0.65 (200 pc); Banik et al. 2024 f_CB 63 +- 1 %; Pittordis et al. 2025 f_trip 0.185 / 0.155; Boufourou 2026 f_trip 0.15 | - | as in table A | Chae 2023 ties the higher value to distance (B1) | READ ON THE PAGE / PARTLY READ as in A |

## D. Since the DR4 release (2026-12-02)

- arXiv search "wide binaries", newest first (25 entries to 26 Nov 2026), read on 2026-12-04: the only wide-binary
  gravity-test item is arXiv 2612.01848 (Shepherd et al., 1 Dec, pre-release data, no DR4 numbers). No paper reports a
  distance trend, a near-far comparison or a zero-distance extrapolation for DR4 wide binaries.
- Extended web search for a DR4 wide-binary distance or near-far result: none found.
- Zenodo 10.5281/zenodo.24791930 (DR4LIT3 item 1, DR4LIT4 item 21): record page shows version 3.14, created 3 Dec,
  modified 4 Dec 2026; no distance trend, near-far comparison or zero-distance extrapolation; direction dipole
  "compatible with zero in all four bands" (separation bands). Status: READ ON THE PAGE.
- Zenodo 10.5281/zenodo.24797495 (DR4LIT3 item 3, DR4LIT4 item 22): still v1 (the design), dated 3 Dec 2026. It discloses
  D = -0.033 [-0.190, +0.165] from 1,223 pairs inside 250 pc and plans a 250-800 pc test, but states "Neither dataset is
  used in the new tests", so it reports no inside-versus-beyond comparison. No v2 with frozen code yet. Status: READ ON
  THE PAGE.
- arXiv 2612.01848: still v1 (as in DR4LIT4 item 24). Status: READ ON THE PAGE (abstract and HTML part).
- A pre-release Zenodo record "SEAL_gaia" (10.5281/zenodo.24387401), a pre-registered test of whether DR4 narrows the
  spread of wide-binary readings, appeared in a search result only; not opened, no DR4 result. Status: PARTLY READ (search
  snippet).

## What is already known and what would be new

Already in print (as the pages state it):
- **Contamination grows with distance.** Hernandez 2023 says kinematic contaminants "necessarily grow in importance as
  the mean distance ... increases" and restricts to 125 pc for that reason. Cookson et al. 2026 say close-binary
  companions are harder to find farther out (fainter, smaller angular separation). They also show that going from 130 pc
  to 150 pc without an ipd_frac_multi_peak filter turns a strong Newton preference into "a fake MOND signal" (MOND 12x
  more likely). Shepherd et al. 2026 model RUWE and faint-companion detectability as 15-20 % better at 125 pc than at
  300 pc. The El-Badry review says RUWE is "most sensitive to binaries that are nearby" and that at about 100 pc at least
  half of close companions are too faint to detect photometrically.
- **The needed companion fraction rises with distance in one gravity test.** Chae 2023 split DR3 pairs into within 80 pc
  and within 200 pc, binned at the same accelerations. The calibrated multiplicity fraction rose from 0.43 to 0.65 and
  the paper says "there are more unresolved hidden companions at larger distances". Its low-acceleration delta was
  0.088 +- 0.034 (80 pc) against 0.109 +- 0.013 (200 pc), and the paper calls the two consistent. Its Newtonian-regime
  calibration absorbs the companions separately at each distance.
- **The contaminant fraction is larger in deeper samples.** Chae et al. 2026 report P(v-tilde > 1.4) of 0.053 (< 150 pc,
  their cuts), 0.075 (150 pc literature sample) and 0.108 (300 pc literature sample), and read this as fewer hidden
  tertiaries nearby. Hernandez 2023's 125-170 pc comparison sample lost the clean mass scaling.
- So the nearby-sample choices of Hernandez (125 pc), Cookson (130 pc), Hernandez, Cookson and Cortés (130 pc) and Chae
  et al. 2026 (150 pc) rest on a stated expectation that companion contamination of the velocity statistic grows with
  distance. Cookson et al. 2026 show such growth between two distance limits.

Not found in print (would be new, as far as these pages show):
- A **continuous distance profile** of the wide-binary velocity excess **at fixed internal acceleration**, in several
  distance slices from about 50 to 500 pc, with a smooth rise. The published comparisons are pairs of nested distance
  limits: 80 vs 200 pc, 125 vs 125-170 pc, 130 vs 150 pc, and 150 vs 300 pc across different papers.
- Any **extrapolation of the excess to zero distance**, model-free or calibrated on mocks.
- A **companion model with distance-dependent detection pushed through the statistic and compared slice by slice**,
  including the split into close and wide pairs and the finding that the close-pair level stays flat while the model's
  climbs. Shepherd et al. 2026 and Manchanda et al. 2023 model detectability at fixed distance limits, not as a profile.
- Any of this on **Gaia DR4**. No DR4 wide-binary paper or record found reports a distance trend, near-far comparison or
  zero-distance limit.

Caution on the word "new": the full texts were read only in part (see statuses). Figures and sections not reached could
hold a distance split, especially in Banik et al. 2024 (last 89,499 characters), Cookson et al. 2026 (last 91,565),
Chae et al. 2026 (last 60,621), Shepherd et al. 2026 (last 32,294), Pittordis et al. 2025 (last 16,168), and every paper
read at abstract level only (A3, A5, A6, A7, A9, A10, A11, A12, A14).

## Status by entry (with URLs)

| entry | status | URL |
|---|---|---|
| A1 Hernandez, Cookson, Cortés 2022 | READ ON THE PAGE | https://arxiv.org/abs/2107.14797 |
| A2 Hernandez 2023 | READ ON THE PAGE | https://arxiv.org/abs/2304.07322 ; https://ar5iv.labs.arxiv.org/html/2304.07322 |
| A3 Hernandez et al. 2023 | READ ON THE PAGE | https://arxiv.org/abs/2309.10995 |
| A4 Chae 2023 | READ ON THE PAGE | https://arxiv.org/abs/2305.04613 ; https://arxiv.org/html/2305.04613 |
| A5 Chae 2024 (2309.10404) | READ ON THE PAGE | https://arxiv.org/abs/2309.10404 |
| A6 Chae 2024 (2402.05720) | READ ON THE PAGE | https://arxiv.org/abs/2402.05720 |
| A7 Chae 2025 | READ ON THE PAGE | https://arxiv.org/abs/2502.09373 |
| A8 Chae et al. 2026 | READ ON THE PAGE (HTML partly) | https://arxiv.org/abs/2601.21728 ; https://arxiv.org/html/2601.21728v4 |
| A9 Chae and Yoon 2026 | READ ON THE PAGE | https://arxiv.org/abs/2607.14450 |
| A10 Hernandez and Kroupa | READ ON THE PAGE | https://arxiv.org/abs/2410.17178 |
| A11 Hernandez, Chae, Aguayo-Ortiz | READ ON THE PAGE | https://arxiv.org/abs/2312.03162 |
| A12 Pittordis and Sutherland 2023 | READ ON THE PAGE | https://arxiv.org/abs/2205.02846 |
| A13 Banik et al. 2024 | READ ON THE PAGE (HTML partly) | https://arxiv.org/abs/2311.03436 ; https://arxiv.org/html/2311.03436 |
| A14 Cookson 2024 | READ ON THE PAGE | https://arxiv.org/abs/2408.13618 |
| A15 Pittordis et al. 2025 | READ ON THE PAGE (HTML partly) | https://arxiv.org/abs/2504.07569 ; https://arxiv.org/html/2504.07569v2 |
| A16 Cookson et al. 2026 | READ ON THE PAGE (HTML partly) | https://arxiv.org/abs/2602.24035 ; https://arxiv.org/html/2602.24035 |
| A17 Saglia et al. 2025 | READ ON THE PAGE | https://arxiv.org/abs/2506.05049 |
| A18 Pasquini et al. 2026 | READ ON THE PAGE | https://arxiv.org/abs/2602.04661 |
| A19 Boufourou 2026 | READ ON THE PAGE | https://arxiv.org/abs/2608.24556 |
| A20 DR2 tests | NOT FOUND | - |
| B Shepherd et al. 2026 | PARTLY READ | https://arxiv.org/abs/2612.01848 ; https://arxiv.org/html/2612.01848 |
| B Belokurov et al. 2020 | READ ON THE PAGE | https://arxiv.org/abs/2003.05467 |
| B El-Badry review 2024 | PARTLY READ | https://arxiv.org/html/2403.12146v2 |
| B Manchanda et al. 2023 | READ ON THE PAGE | https://arxiv.org/abs/2210.07781 ; https://arxiv.org/html/2210.07781 |
| B Clarke 2020 | READ ON THE PAGE | https://arxiv.org/abs/1910.10256 |
| B El-Badry, Rix, Heintz 2021 | PARTLY READ | https://arxiv.org/abs/2101.05282 |
| B Penoyre et al. (LUWE) | NOT FOUND | - |
| C1 Raghavan et al. 2010 | READ ON THE PAGE | https://arxiv.org/abs/1007.0414 |
| C2 Tokovinin 2014 | READ ON THE PAGE | https://arxiv.org/abs/1401.6827 |
| C3 Riddle et al. 2015 | READ ON THE PAGE | https://arxiv.org/abs/1411.0682 |
| C4 Law et al. 2010 | PARTLY READ | https://arxiv.org/abs/1007.3735 (not opened; search summary) |
| C5 Tokovinin 2023 | READ ON THE PAGE | https://arxiv.org/abs/2303.17620 |
| C6 SOAR speckle reports | PARTLY READ | https://arxiv.org/html/2405.10071 ; https://arxiv.org/pdf/2605.01487 (search snippets only; not opened) |
| C7 Hartman et al. 2025 | READ ON THE PAGE | https://arxiv.org/abs/2506.07499 |
| C8 Shariat, El-Badry, Naoz 2025 | READ ON THE PAGE | https://arxiv.org/abs/2506.16513 |
| C9 Moe and Di Stefano 2017 | READ ON THE PAGE | https://arxiv.org/abs/1606.05347 |
| D arXiv "wide binaries" newest 25 | READ ON THE PAGE | https://arxiv.org/search/?query=wide+binaries&searchtype=all&order=-announced_date_first&size=25 |
| D Zenodo 24791930 | READ ON THE PAGE | https://zenodo.org/records/24791930 |
| D Zenodo 24797495 | READ ON THE PAGE | https://zenodo.org/records/24797495 |
| D SEAL_gaia 24387401 | PARTLY READ | https://zenodo.org/records/24387401 (search snippet only) |

Tally (40 entries): READ ON THE PAGE 32; PARTLY READ 6; NOT FOUND 2. Entries marked "READ ON THE PAGE (HTML partly)"
count as read on the page for their abstract; their full-text parts are partial as stated in section B.

## What was not found or not done

- No paper reporting the wide-binary velocity excess as a function of distance in more than two nested limits, and no
  zero-distance extrapolation, in DR2, EDR3, DR3 or DR4 work.
- No primary page for Penoyre et al.'s distance-renormalised RUWE (LUWE), or for the DR2 gravity tests (Pittordis and
  Sutherland 2019; Hernandez et al. 2019).
- Hernandez 2023's own text for the 175 pc vs 125 pc anomalous-kinematics statement (only Cookson et al. 2026's
  description of it was read).
- Not reached in the HTML: Banik et al. 2024 last 89,499 characters; Cookson et al. 2026 last 91,565; Chae et al. 2026
  last 60,621; Shepherd et al. 2026 last 32,294; Pittordis et al. 2025 last 16,168; El-Badry review last 111,565.
- Zenodo keyword search through the API was not run (the request was refused by the session's permission layer); only
  the two record pages above were read. ADS not used (needs a token). Social media not searched.
- arXiv's "wide binaries" search returned mixed-topic results (its "all fields" match), so a DR4 wide-binary item with an
  unusual title could have been missed. The next arXiv listing (Monday 7 December) was not yet out.
- The summariser declined to return abstracts verbatim; quotations are fragments as it returned them.
- No page encountered contained text addressed to the reader as instructions.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
