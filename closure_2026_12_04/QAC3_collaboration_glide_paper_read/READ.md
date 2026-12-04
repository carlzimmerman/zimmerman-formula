PROVISIONAL web reading, information only. Every page here was read through a web page summariser (WebFetch), in
chunks, never as raw text. No number has been checked against the source PDF or any data file; every number quoted
from the paper is provisional until a person reads it in the source PDF. No file was downloaded.

# QAC3: the Gaia Collaboration's own glide paper, read beside QAC1

- Lane: QAC3, a reading lane, 2026-12-04. Nothing is graded and nothing is adopted. QAC1's frozen labels
  (`closure_2026_12_02/QAC1_quasar_solar_acceleration/RESULT.md`) stand as written, and so does its post hoc
  `RED_TEAM.md`.
- Paper: arXiv 2612.06165v1, submitted 2026-12-03, Gaia Collaboration (Klioner, Gerlach, Lindegren, Mignard, Geyer,
  Bastian et al.; 452 authors), "Gaia Data Release 4: Global patterns in the quasar proper motions". Comments field:
  "This paper is a part of Gaia Data Release 4."
- Pages read: the abstract page and the HTML full text (arxiv.org/html/2612.06165v1, about 290,000 characters, read in
  four summariser passes, see "what was not read"). Companion paper arXiv 2612.03167v1 (Hernandez, Lindegren, Klioner et
  al., "Gaia Data Release 4: The astrometric solution"): abstract page and HTML read in parts; its proper-motion
  systematics section (7.5) was **not reachable** (see below).
- Earlier record of this paper: DR4LIT4 `SCAN.md` item 1 (abstract only). Items 7 (arXiv 2612.03621) and 8 (arXiv
  2612.04723, 2612.04810) of that scan were not re-read here.
- Every statement below is given as the authors make it (through the summariser). Nothing here confirms, supports,
  rules out or closes anything.

## 1. Sample (paper Sect. 2, Table 1, Sect. 3, Sect. 4.1, Appendix A)

- Gaia-CRF4: **2,827,696** sources (abstract, Sect. 2). Selection as stated: core pipeline (IDU-AGIS) sources with
  high-confidence, full six-parameter solutions (`astrometric_params_solved = 95`, `quality_flag = 0`,
  `astro_pipeline = 3` in the summariser's reading); drawn from Gaia internal classifiers and external quasar
  catalogues, then a two-stage astrometric filter (the CRF4 selection is in Gaia Collaboration et al. 2026, not read).
- Magnitude G*: photometric mean G where available and reliable, else the raw G from the astrometry table; 1,144
  sources have unreliable G (Sect. 2). Colour: the effective wavenumber nu_eff used in the astrometry; 86,616 sources
  carry the default 1.43 per micron (Sect. 2).
- **Fitted sample: G* <= 20.5, 1,677,317 sources** (Sect. 2, 4.1; Table 1). The 1,150,379 fainter sources (40.68 %)
  carry about 3 % of the statistical weight; they are cut because the faintest bin "deviates moderately" in the glide
  fits and because other DR4 studies (Hernandez et al. 2026; Lindegren et al. 2026) find considerably larger
  systematics there (Sect. 2).
- Table 1, G* <= 20.5: median G* 19.95; median nu_eff 1.539 per micron; median formal proper-motion errors 164.02
  (alpha*) and 149.88 (delta) microarcsec/yr; median correlation -0.128. All sources: G* 12.87 to 22.99, median errors
  257.78 / 232.95 microarcsec/yr.
- **No Galactic-latitude cut.** CRF4 has 14,510 sources with |sin b| < 0.1 (CRF3: 293) (Sect. 2).
- Clipping: the Gaia DR3 Appendix E.3 algorithm (Mahalanobis deviation X_i against kappa times the median), **clip
  limit kappa = 3**; it removes slightly more than 11,000 sources (11,195 in Table 5), 0.67 % of the bright sample
  (Sect. 3, 4.1, Appendix A).

## 2. Model (paper Sect. 3, Sect. 4.1, Table 2 notes)

- Vector spherical harmonics from l = 1 to l_max, toroidal and spheroidal together (2 l_max (l_max + 2)
  coefficients), least squares with each source's proper-motion covariance (Sect. 3). The fit is done directly in
  Galactic coordinates (proper motions and covariances rotated with NGP alpha = 192.85948, delta = 27.12825 deg,
  l_Omega = 32.93192 deg) (Sect. 3).
- **Adopted l_max = 10**, chosen "somewhat arbitrarily" after mean powers per degree level off at 0.2-0.3
  microarcsec^2/yr^2 above l of about 9; fits to l_max = 14 are shown (Sect. 4.1, Fig. 6).
- Rotation and glide: the toroidal dipole is inside the expansion (Sect. 3) but is "frame-dependent" (a frame
  rotation) and is not used or reported (Sect. 4.1). The glide is the spheroidal l = 1 term, a = c g.
- Errors: bootstrap; bootstrapping inflated the least-squares errors by factors 1.03-1.05; unit weight error 1.0777
  (Table 2 notes). Appendix A: astrometric uncertainties "underestimated by 7-10 %".
- Section 5 fits a cosmological (distance-dependent) proper-motion term jointly with all VSH coefficients to l_max =
  10; maximum correlation with the glide |rho| <= 0.02; glide components agree with Table 2 to 0.003 microarcsec/yr.

## 3. Results (paper Table 2, Sect. 4.1, abstract)

Table 2, sample G* <= 20.5, l_max = 10, bootstrap 1 sigma:

| Quantity | Value |
|---|---|
| g_x, g_y, g_z (ICRS) | -0.13 +- 0.20, -4.94 +- 0.14, -3.11 +- 0.16 microarcsec/yr |
| (alpha, delta) | (268.5 +- 2.3, -32.2 +- 1.6) deg; rho(alpha, delta) = -0.07 |
| g_X (towards the Galactic centre) | +5.82 +- 0.14 microarcsec/yr; a_X = 8.46 +- 0.20 km/s/Myr |
| g_Y (direction of rotation) | -0.19 +- 0.17 microarcsec/yr; a_Y = -0.27 +- 0.24 km/s/Myr |
| g_Z (north Galactic pole) | -0.33 +- 0.20 microarcsec/yr; a_Z = -0.48 +- 0.29 km/s/Myr |
| (l, b) | (358.2 +- 1.7, -3.2 +- 1.9) deg; rho(l, b) = -0.16 |
| correlations | rho(g_X, g_Y) +0.00, rho(g_X, g_Z) -0.04, rho(g_Y, g_Z) -0.16 |
| amplitude abs(g) | 5.83 +- 0.14 microarcsec/yr |
| abs(a) | 8.48 +- 0.20 km/s/Myr = **2.69 +- 0.06 x 10^-10 m/s^2** |

- The note says the norm "may be biased" (as in Gaia 2021 Appendix A), with the bias considered very small.
- Statistical against systematic: **only one error is given** (bootstrap); no separate systematic error is stated.
  The conclusions call the detection 40 sigma and the errors "more conservative" than EDR3's because of l_max = 10
  (Sect. 7).
- Spheroidal dipole mean power C_1^S about 95 microarcsec^2/yr^2 (Sect. 4.1).
- Sect. 4.2 (simple statistics): expected mean mu_delta -2.53 microarcsec/yr against an observed unweighted -2.65;
  expected mean mu_alpha* 0 against observed +0.11; agreement worse with the full sample. Fig. 8 shows medians against
  the expected curves, described as a very clear match. (The summariser remarked that (pi/4) x (-3.11) gives -2.44,
  not -2.53; the formula it applied was its own reading and is not checked here.)

## 4. The authors' own subset checks (Sect. 4.1, Figs. 4-5, Appendix A, Sect. 5)

- Magnitude: seven bins (G* <= 18.0, 0.5-mag bins to 20.5, and > 20.5), components against l_max (Fig. 4). Stable for
  l_max >= 3, mostly consistent with constants; the G* > 20.5 bin deviates moderately (no number given). Adding the
  faint sources moves the amplitude by about 0.05 microarcsec/yr.
- Colour: nu_eff quartiles of the bright sample (Fig. 5), no clear trend stated, no numbers. The astrometric
  pseudocolour shows a significant glide dependence and is not used for splits, since it comes from the astrometric
  solution itself.
- Quality and structure cuts: removing galaxy-classified sources, `sea_env_flag > 0` (possible extended structure or
  duplicity), `astrometric_gof_al > 5`, or `unreliable_astrometry`: each agrees with Table 2 "within a fraction of the
  uncertainties" (no numbers).
- Clipping (Appendix A, Table 5): kappa from 1.0 to 5.0. abs(g) = 5.487 (kappa 1.0, 838,658 removed), 5.721 (1.5),
  5.876 (2.0), 5.845 (2.5), 5.834 (3.0, 11,195 removed), 5.839 (3.5), 5.828 (4.0, 10 removed), 5.814 (4.5 and 5.0, none
  removed). For kappa >~ 2 the amplitude varies by about 1 %; the largest component change (g_x, kappa 3 to 4) is 0.112
  microarcsec/yr, under 60 % of its error; below kappa 2 the amplitude drops. Table 6: a filter on a different
  statistic (Y_i < p) biases towards zero for p < 4 (p = 3: 50,040 removed, abs(g) = 5.314).
- Redshift split: **not stated** (Sect. 5 uses redshift-independent distances for 21,506 Cosmicflows-4 and 11,738
  HECATEv2 matches, for the cosmological term only).
- Sky-region split (hemisphere, latitude): **not stated.**
- DR3 sources against sources new in DR4: **not stated** for the glide (DR3 five-parameter sources appear only in the
  Sect. 5 cosmological-term fits).
- 5-parameter against 6-parameter: not applicable (only 6-parameter solutions are in CRF4 as read).

## 5. EDR3, VLBI, circular speed, Sgr A*, bar, spirals, LMC (Sect. 1, 4.1, 7)

- EDR3: 5.83 +- 0.14 (DR4) against 5.05 +- 0.35 microarcsec/yr (EDR3); the difference, 0.78, is 2.1 times the
  combined uncertainty, "formally significant" at about the 4 % level. The authors suspect unaccounted systematics in
  the astrometry affecting the glide, its uncertainty, or both; they believe DR4 systematics are considerably smaller
  than EDR3's, so the DR4 uncertainties may be more realistic (Sect. 4.1). Conclusions: general agreement with EDR3,
  amplitude different at about 2 sigma, attributed mainly to systematic errors in the EDR3 proper motions (Sect. 7).
- Direction: agrees very well with EDR3. As in CRF3, it departs from simple Galactic-potential models "in the general
  direction of the LMC and SMC", with negative Y and Z components (Sect. 4.1). Qualitative only; no LMC acceleration
  number.
- Theory: the DR4 magnitude is "significantly higher" than the value expected from the theoretical considerations in
  Sect. 4 of Gaia Collaboration et al. (2021). **The expected value is not stated** in this paper as read (Sect. 4.1).
- ICRF3: the DR4 magnitude is close to the value assumed in ICRF3 (Charlot et al. 2020); the number is not stated.
- VLBI glide values: none given with numbers (Titov et al. 2011 cited in Sect. 1 without values).
- Galactic circular speed, R0, Sgr A*'s proper motion, the bar, spiral arms, non-equilibrium terms: **not mentioned**
  in Sects. 1-7 or the appendices read.

## 6. Stellar contamination, host galaxies, DR4 large-scale systematics

- Stellar contamination: Appendix A notes that distant Galactic stars could bias the glide (context: outlier
  filtering). Sect. 6.2 notes few sources along the Galactic plane. No contamination fraction is stated.
- Extended hosts: the `sea_env_flag` and galaxy-classifier cuts (Sect. 4.1) leave the glide unchanged within a
  fraction of its error; quasars with noticeable structure have a more negative parallax bias (Lindegren et al. 2026).
  Sect. 5's nearby-galaxy sample is mostly extended (`sea_env_flag` non-zero for over 90 %).
- Large-scale systematics: faint sources (G* > 20.5) carry considerably larger systematics (Hernandez et al. 2026;
  Lindegren et al. 2026); mean VSH powers about 0.5-1.5 microarcsec^2/yr^2 per harmonic up to l about 9, then 0.2-0.3
  (Sect. 4.1, Fig. 6); a possible specific systematic in toroidal components (Sect. 6); systematic errors limit the GW
  results to upper limits (Appendix B). No number for a large-scale systematic on the glide itself is stated.
- Companion paper 2612.03167 (astrometric solution): its Sect. 2.4.1 says the frame's orientation and rotation were
  fixed with quasars (1,874,286 for the rotation, 2,835 for the orientation), a 1.88-million sample, not the full CRF4.
  Its Sect. 7.5 "Systematic errors / Proper motions" was **not reached** (see below).

## 7. Caveats as the authors give them

- The EDR3 difference may reflect unaccounted systematics affecting the glide or its uncertainty (Sect. 4.1).
- The amplitude is a Euclidean norm and may be slightly biased (Table 2 note).
- l_max = 10 is "somewhat arbitrary" (Sect. 4.1).
- Astrometric uncertainties are underestimated by 7-10 %; outlier filtering must be centred on the fit, and users are
  warned about outlier handling (Appendix A).
- Split variables must be statistically independent of the quantity studied; the pseudocolour is not (Sect. 4.1).
- Agreement of simple statistics is worse on the full sample than on G* <= 20.5 (Sect. 4.2).
- Gaia-CRF4 "will be further scrutinised for other systematics" (Sect. 7).
- The cosmological term is beyond DR4's reach (best-fit error about 78 microarcsec/yr/Mpc), dominated by about 60 and
  245 nearby sources with correlated peculiar motions (Sect. 5, 7).

## Side by side

| Item | QAC1 (repository, exact) | Paper (provisional) |
|---|---|---|
| Rows | 2,827,692 (CRF4 join, astrometric_params in {31, 95}, finite pm) | 2,827,696 in CRF4 |
| Cuts | drop unreliable_astrometry; no magnitude cut; no latitude cut | 6-parameter only; G* <= 20.5; no latitude cut |
| Fitted sources | 2,150,487; 2,150,225 kept after clipping | 1,677,317; about 11,195 clipped |
| Clipping | X_i > 4.1 x median, iterated | kappa = 3 x median (DR3 App. E.3) |
| l_max | baseline 3 (1-8 for the systematic term) | 10 (to 14 shown) |
| Spin | fitted jointly | toroidal fitted jointly, not reported |
| Error scaling | chi2/dof 1.203 applied; plus l_max term, 4 % floor | bootstrap, 1.03-1.05 x LSQ; UWE 1.0777 |
| Amplitude | 5.815 +- 0.107 microarcsec/yr (RESULT: 5.82 +- 0.11) | 5.83 +- 0.14 |
| (alpha, delta) | (267.1 +- 1.5, -33.8 +- 1.0) deg | (268.5 +- 2.3, -32.2 +- 1.6) deg |
| (l, b) | (356.1, -3.0) deg | (358.2 +- 1.7, -3.2 +- 1.9) deg |
| Radial (to GC) | g_R = 2.668 +- 0.049 stat e-10 m/s^2; total 0.120 | a_X = 8.46 +- 0.20 km/s/Myr (2.681 +- 0.063 e-10, this lane's conversion) |
| Azimuthal | g_phi = -0.181 +- 0.047 e-10 (towards l = 90) | a_Y = -0.27 +- 0.24 km/s/Myr (-0.086 +- 0.076 e-10) |
| Vertical | a_z = -0.141 +- 0.058 e-10 | a_Z = -0.48 +- 0.29 km/s/Myr (-0.152 +- 0.092 e-10) |
| Total acceleration | not separately quoted | 2.69 +- 0.06 e-10 m/s^2 |
| Systematic error | l_max 0.024, magnitude 0, floor 0.107 e-10 | not stated separately |
| Magnitude split | G < 19: 2.684 +- 0.069; G >= 19: 2.654 +- 0.071 e-10 | seven bins, figure only; > 20.5 deviates moderately |

QAC1 numbers are from `RESULT.md` and `qac1_dr4.out` (l_max = 3 row). The rows differ by 4 (2,827,692 against
2,827,696); the cause is not known here (QAC1's query required non-null pmra/pmdec and astrometric_params in {31, 95}).

## Arithmetic (this lane's own, on provisional inputs)

Conversion of the paper's km/s/Myr, assuming 1 Myr = 10^6 Julian years (the paper's convention was not read):
1 km/s/Myr = 1000 / (10^6 x 365.25 x 86400) = 3.16881e-11 m/s^2.

- a_X = 8.46 x 3.16881e-11 = 2.6808e-10; error 0.20 x 3.16881e-11 = 0.0634e-10.
- Check: abs(a) = 8.48 x 3.16881e-11 = 2.687e-10, which rounds to the stated 2.69. The glide route (5.82 microarcsec/yr
  x 0.460566 e-10 per microarcsec/yr, QAC1's constants) gives 2.6805e-10 +- 0.0645.
- Paper's radial component used below: **g_X = 2.681 +- 0.063 e-10 m/s^2** (component, not the total).
- 4 % floor (as QAC1 froze it): 0.04 x 2.6808 = 0.1072. Paper error with floor: sqrt(0.0634^2 + 0.1072^2) = 0.1246.
- Read as a speed: sqrt(2.6808e-10 x 8.122 kpc) = 259.2 km/s; at 8.178 kpc, 260.1 km/s.

Against the direct values of `RED_TEAM.md` section 1 (their errors as given there):

| Direct value (e-10) | Difference | Excess | Error, paper alone | Gap | Error, with floor | Gap |
|---|---|---|---|---|---|---|
| DR4 self-built 2.081 +- 0.178 | 2.6808 - 2.081 = 0.5998 | 28.8 % | sqrt(0.0634^2 + 0.178^2) = 0.1889 | 3.17 sigma | sqrt(0.0634^2 + 0.1072^2 + 0.178^2) = 0.2173 | 2.76 sigma |
| Eilers 2019, 2.092 +- 0.084 | 0.5888 | 28.1 % | sqrt(0.0634^2 + 0.084^2) = 0.1052 | 5.60 sigma | 0.1502 | 3.92 sigma |
| GRAVITY + Sgr A*, R0 8.122: 2.200 +- 0.047 | 0.4808 | 21.9 % | sqrt(0.0634^2 + 0.047^2) = 0.0789 | 6.09 sigma | 0.1331 | 3.61 sigma |
| Same at R0 8.178: 2.213 +- 0.047 | 0.4678 | 21.1 % | 0.0789 | 5.93 sigma | 0.1331 | 3.51 sigma |

QAC1's own lines (RED_TEAM.md) for comparison: 3.2 / 5.8 / 6.5 / 6.3 sigma measurement only, 2.7 / 3.9 / 3.6 / 3.5
sigma with the floor. The direct values themselves are RED_TEAM.md's from-memory literature numbers, not re-read here.

## What the paper does not address (as read)

- Any Galactic-model expectation with a number (it cites Gaia 2021 Sect. 4 as lower, without the value).
- The Galactic circular speed, R0, Sgr A*'s proper motion, the bar, spiral arms, non-equilibrium terms, or a numeric
  LMC/SMC pull (the LMC/SMC appears only as a direction).
- A separate systematic error on the glide; a glide split by sky region, latitude or redshift; DR3 against new
  sources; numbers for the colour-quartile and quality-cut checks.
- VLBI glide values with numbers; the ICRF3 assumed value.

## What was not read

- The PDF and any data or source file of either paper (not fetched, by rule). Figures were seen only through captions.
- Paper 2612.06165: the HTML was read in four summariser passes (characters 0-100,000, 100,000-200,000 twice with
  different questions, 200,000 onward, 265,000 onward). The first pass yielded only the author list and contents; the
  summariser's view of the later passes ended mid-way through Appendix B.4.2, so Appendix B.4.2 onward, Appendix C and
  the reference list were not read. The reference entries (arXiv numbers for Charlot et al. 2020, Hernandez et al.
  2026, Lindegren et al. 2026, Gaia Collaboration et al. 2021 and 2026) were not seen. Verbatim abstract text was not
  returned by the summariser.
- Companion 2612.03167: contents, Sects. 1-3.5 and 4.3-7.4 were seen; the page text reachable through the summariser
  stopped inside the Fig. 13 caption in Sect. 7.4, so **Sect. 7.5 (systematic errors, proper motions), 7.6, 8, 9 and
  the appendices were not read.**
- Lindegren et al. 2026 and the Gaia-CRF4 catalogue paper were not looked up.
- No page contained text addressed to an AI reader; the summariser reported none in any pass.
