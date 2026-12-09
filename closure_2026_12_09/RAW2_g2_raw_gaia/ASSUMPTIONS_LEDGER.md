# RAW2 assumptions ledger: every ingredient in the current G2 grade and in the DR4 wide-binary gamma-hat

Written 2026-12-09, before any read of data by this lane. Information only: adopts nothing, changes no gate word.
kappa = 1/2 and 5.41 FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10 m s^-2) never pooled.

Marks: **RAW** = a Gaia DR4 catalogue value as ESA serves it; **OURS** = a step written in this repository from
stated physics or arithmetic, with no fitted external calibration inside it; **EXTERNAL** = a number, table, recipe or
population model taken from someone else's work (a data team, a paper, a survey) and not re-derived here.

## 0. What G2's grade actually rests on (read first)

G2's line is **Arm A's band**, the law's own forecast through the registered pipeline: gamma_inf 1.1614-1.1814
(canonical), 1.1917-1.2267 (alt) (FREEZE.md row G2; PRX1 section 3 (b)). Form B predicts Newton at binaries:
gamma_v - 1 = 8.1e-6 at 20 kAU (C6, CQ2 95303af61c). **So G2 FAILS for form B by comparing form B's prediction with
the law's band. No DR4 number enters that comparison.** Data enter G2 only through Carl's decision 12-09b item 2
(G2-R): if a registered D15 sample lands LAW_FIRST_EXCLUDED (anchor - gamma-hat >= 3 sigma_b), G2 is retired as
data-contradicted. G15 is the registered DR4 label (UNDECIDED, gamma-hat 1.1375 / 1.1575, sigma_b 0.0629 / 0.0572).

Two consequences for this lane:
1. Nothing a DR4 rebuild finds can change G2's word directly: PRX1 section 2 (a) says any sample built from DR4 data
   in hand is post hoc and reads as information only. RAW2's label is printed beside G2 and G15, never in place of
   them.
2. The question "does G2 rest on data teams' assumptions?" therefore splits in two: (a) the grade itself rests on no
   data assumption at all (theory vs band); (b) whether the data could ever trigger G2-R depends on where an honest
   gamma-hat sits and how wide sigma_b is, and that does rest on the items below.

## 1. Inputs to the registered DR4 gamma-hat (the 7,416-pair catalogue, `wide_binary_pipeline.py` sha 7c884e0e...)

| # | ingredient | where it lives | as used in the registered grade | mark |
|---|---|---|---|---|
| A1 | positions, parallaxes, proper motions, their errors, pmra-pmdec correlation, G, BP-RP, RV and its error | `gaiadr4.gaia_source` via our ADQL (G3_queries.adql), `stage_A_nss0.npz` (sha 2bc0ea72...) | as served | **RAW** |
| A2 | the astrometric solution itself (5/6-parameter fit over 66 months, attitude, calibration, frame) | ESA's AGIS processing | inside every A1 number | **EXTERNAL** (unavoidable; it IS the raw product) |
| A3 | formal errors taken at face value | ESA | used as given in cuts; the MODEL uses a G-table instead (A16) | **EXTERNAL** |
| A4 | parallax zero point | ESA (no correction applied) | none applied | **EXTERNAL** (by omission) |
| A5 | RUWE < 1.4, ipd_frac_multi_peak <= 2 | ESA quality indicators; thresholds from the literature | cuts | **EXTERNAL** (indicator RAW, threshold EXTERNAL) |
| A6 | non-single-star screen (either star in an NSS table) | ESA NSS pipeline (`G5_superset_ids.npz`) | cut | **EXTERNAL** |
| B1 | star-level crowding cut (> 30 phase-space neighbours) | El-Badry+2021 recipe, transcribed | cut | **EXTERNAL** |
| B2 | pair search: parallax test (6 sigma under 4", else 3 sigma) and PM test dmu < 0.44428 plx^1.5 theta^-0.5 + 2 sigma (orbital speed bound at an assumed mass) | El-Badry+2021 | cut | **EXTERNAL** |
| B3 | triple and cluster removal (>= 2 neighbouring pairs within 5 pc / 5 km/s) | El-Badry+2021 | cut | **EXTERNAL** |
| B4 | chance-alignment probability R_chance < 0.01 from 7-D Gaussian KDEs on shifted skies, bandwidth 0.2, Table A1 features | El-Badry+2021 | cut (rung 0.001 moves gamma-hat +0.08 / +0.06) | **EXTERNAL** |
| B5 | `|b| > 15`, G < 17, d < 250 pc, parallax S/N >= 40, parallax consistency, 2-30 kAU, total mass 0.464-4.31 Msun | registered cut list | cut | **OURS** (choices, stated in the pre-registration) |
| B6 | RV screen: reject if both RVs and abs(RV1 - RV2) > max(3 sigma, 3 v_c) | registered | cut | **OURS** |
| C1 | mass from absolute G magnitude, Banik+2024 eq. 6 cubic, no extinction, no metallicity term | `mass_of_MG` | every v_c | **EXTERNAL** |
| C2 | distance: mean of 1/parallax of the two stars | builder | every s and v | **OURS** (arithmetic) |
| C3 | relative sky velocity = 4.74047 x abs(Delta mu) x d, **no perspective correction** (the pair's shared motion seen along two different lines of sight, and the RV term v_r x theta, are left in) | builder `frozen_cuts` | every v_perp | **OURS, but an approximation that is wrong at first order in theta** |
| D1 | eccentricity distribution f(e) = 2e (thermal); flat bracketed | pipeline header | model | **EXTERNAL** |
| D2 | semi-major axis distribution a^-1.6 over [1, 60] kAU | pipeline | model | **EXTERNAL** |
| D3 | mass distribution M1 U(0.45, 1.25), q U(0.3, 1), volume-uniform distances | pipeline | model (selection effects) | **EXTERNAL**/assumed |
| D4 | 5 % Gaussian mass noise | pipeline | model | **EXTERNAL**/assumed |
| D5 | boost applied as a velocity scaling at the true 3-D separation, gamma(y) = 1 + (gamma_inf - 1) yE / (yE + y) | pipeline | model | **OURS** (the framework's declared shape) |
| D6 | external field 1.9 a0 (McMillan-2017-class) setting yE | pipeline | model shape | **EXTERNAL** number inside **OURS** shape |
| D7 | **no hidden companions, no chance alignments, no unbound co-moving pairs in the model** (contamination is handled only by cuts B2-B4, A5, A6, B6) | pipeline | model | **assumption by omission** |
| D8 | error model: per-G table (DR3 values x (66/34)^-1.5) instead of each pair's own covariance | pipeline `sigma_pm` | model noise | **EXTERNAL**/approximate |
| E1 | statistic: medians of v~ in 8 log y bins, v~ < 6 | pipeline | estimator | **OURS** |
| E2 | kappa anchored on log y >= 0.5 bins as a Gaussian prior, profiled over deep bins | pipeline | estimator | **OURS** |
| E3 | sigma_sys(b) from the O12 rung procedure (seed mean NSS-off, R_chance and 3-20 kAU rungs) | O12 | sigma_b | **OURS** procedure over **EXTERNAL** rungs |

## 2. What is already known about the levers (from the record, not re-derived here)

- The estimator is a lever: our frozen estimator on Devine's pairs reads 1.17, his statistic 1.02 (DLC1); his
  statistic does not mask a planted boost (EBM1); his fast-pair tail carries about 1/5 of our excess (EBM2, EBM4);
  the excess sits in the bulk of the 14-30 kAU bin (EBM2), dropping that bin moves ours only 0.035 / 0.050 (DLC4).
- Companions: DR4TS1 could not exclude a boost under a companion population; DR4EA1 says companions at 30-1,000 AU
  are invisible to 66 months of astrometry at 100-500 pc.
- R_chance rung 0.001 moves gamma-hat UP by +0.07 to +0.11 in every build (section 1.5 stability fails there).
- GUM1: Gaia's simulated sky gives pairs one shared motion; it is NOT a Newtonian null (not re-proposed here). Its
  raw-sky check shows the shared motion's perspective alone reaches v~ up to 0.14 at 2-30 kAU (item C3).

## 3. What RAW2 replaces, and how (details frozen in FROZEN_CRITERIA.md)

| item | RAW2 replacement | new mark |
|---|---|---|
| C3 | exact 3-D perspective correction: each star's velocity rebuilt as d mu + RV n on its own line of sight, the pair's difference projected on the sky plane at the mean direction; missing RVs carried as a disclosed noise term | **OURS** |
| D8, A3 | each pair's own 2x2 relative-PM covariance from both stars' errors and correlations; distance error and RV-term error added; error inflation swept | **OURS** (+ swept) |
| B2, B3 | our own pair search: wide velocity window (v~ up to 6 + 3 sigma), parallax test from the two parallaxes and their errors only, isolation rule from the same window | **OURS** |
| B4, D7 (chance) | expected chance counts per (y, v~) cell from shifted-sky searches run through the identical search; subtracted in the likelihood, never as a per-pair cut | **OURS** |
| D7 (companions) | an analytic hidden-companion model (photocentre velocity of an inner orbit, least-squares averaged over the 66-month baseline, removed when resolved or when its wobble would raise RUWE); the fraction f_trip FITTED to the data; the inner-orbit population parameters swept | **OURS** model, **EXTERNAL** population ranges (swept) |
| D1 | eccentricity index alpha in f(e) proportional to e^alpha FITTED (profiled on a grid) | **OURS** |
| D2 | separation slope lambda measured from our own pairs' dN/ds (power law, scale-free conditioning) | **OURS** |
| D3, D4 | each pair's own s, M, d enter its own mock; mass scatter swept | **OURS** (+ swept) |
| E1, E2 | full binned likelihood over (log y, v~) cells, Poisson, with kappa FREE (flat prior) | **OURS** |
| C1 | kept (no analytic substitute exists); disclosed nuisance swept: mass slope and scale | **EXTERNAL** (swept) |
| A5, A6 | kept as primary for comparability; flipped (RUWE 1.2 / 2.0, NSS screen off) | **EXTERNAL** (flipped) |
| A2, A4 | kept; parallax zero point swept +-0.04 mas | **EXTERNAL** (swept) |
| D5, D6 | kept: the framework's own shape and the field number that defines Arm A's band | as before |

Items that stay EXTERNAL after this lane: A2 (ESA's astrometric solution), C1 (the mass-luminosity relation), the
ranges over which the inner-orbit population is swept, and the RUWE / NSS / ipd indicators. Each is either swept over
a stated range or flipped, and the result table says whether flipping it moves the word.
