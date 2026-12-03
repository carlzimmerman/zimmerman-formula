# DR4TR1 frozen criteria: can a standard population of unresolved inner binaries, with Newtonian gravity, reproduce the DR4 wide-binary excess?

**POST HOC, information only.** No registered word changes: the 250 pc DR4 wide-binary labels and DR4CS1 stay UNDECIDED on
both footings. Nothing is adopted. kappa = 1/2 and 5.41 FITTED. Footings (canonical a0 9.36e-11, alt 1.13e-10 m s^-2) are never
pooled. No a0 enters the companion population, the r_b statistic or any r_b row; a0 enters only the gamma-hat fit (per footing).
Nothing written by this lane may say the data confirm, support, rule out or close anything. No network, no new data.

Committed alone, before any script of this lane or any model number exists.

## 0. Disclosure

The data numbers in section 4 were seen before this file was written (they are the published outputs of DR4SX1, DR4UX1,
DR4UG1, DR4BF1, DR4OF1, DR4HC1, DR4RV1). Also seen: DR4CS1's companion template H4 (`cs1_h4.py`, its calibration and its
run outputs: on the 250 pc catalogue's own pairs, its clean set R read an r_b excess of about +0.08 and a gamma-hat excess of
about +0.045), DR4OF1's fitted companion term, and DR4LIT2's PROVISIONAL scan line on unresolved triples. The population
brackets below were written from memory and from H4's frozen source distribution, not tuned to these numbers.

## 1. Population (every number PROVISIONAL, from memory; bracket low / central / high)

Each visible component star of a wide pair (mass M = the catalogue's photometric mass) is given an inner companion with
probability f(M), drawn independently for the two stars.

| item | low | central | high | remembered source |
|---|---|---|---|---|
| companion fraction f(M): 0.27 for M <= 0.6 Msun, 0.46 for M >= 0.8 Msun, linear between (= H4's frozen law), times a scale s_f | s_f 0.75 | s_f 1.00 | s_f 1.50 (each star capped at 1) | Raghavan et al. 2010 (FGK, about 0.44-0.46); Winters et al. 2019 (M dwarfs, about 0.27); Duchene & Kraus 2013 review |
| period: log10(P / d) normal, mean mu_P, width 2.28 | mu_P 4.6 | 5.03 | 5.4 | Raghavan et al. 2010 (5.03, 2.28); M dwarfs peak nearer 4.6-4.7 (Winters et al. 2019, peak about 20 AU) |
| mass ratio q = M_c / M in [0.1, 1], p(q) ~ q^g_q | g_q -0.5 (more low q) | g_q 0 (flat) | g_q +0.5 (more near-equal) | Raghavan et al. 2010 (roughly flat); Moe & Di Stefano 2017 (flat with a twin excess) |
| eccentricity (P >= 12 d; circular below 12 d) | uniform [0, 0.5) | uniform [0, 0.9) (= H4) | thermal f(e) = 2e, e < 0.95 | Raghavan et al. 2010 (flat-ish); thermal as the dynamical upper case |
| orientation, phase | isotropic, uniform | | | standard |
| dynamical stability | the inner relative semi-major axis must be below s / 3 (s = the pair's projected separation), otherwise the star has no inner companion (H4's rule) | | | Eggleton / Mardling-Aarseth-type criteria, PROVISIONAL |

"Low" and "high" are labels of the bracket ends, not of the effect. Which end raises the excess is read from the model alone
(section 5) and fixes the two corners.

## 2. Observables (per drawn inner binary; H4's detector model, `cs1_h4.py`, imported read-only, with its frozen calibration `cs1_h4_calib.json`)

- Light: the builder's mass-luminosity relation extended below 0.232 Msun (H4's `mg_of_mass_ext`); companions below 0.075 Msun emit
  nothing. Unresolved (separation at mid-baseline rho < 1.2 arcsec): Gaia sees the photocentre, moving on the relative orbit times
  (beta - B), beta = L_c / (L + L_c), B = q / (1 + q); the star's G brightens by 2.5 log10(1 + L_c / L). Resolved (rho >= 1.2 arcsec):
  the visible star moves with its own reflex (factor -B), no blend.
- Astrometry: 70 epochs over DR4's 66 months, random scan angles, a 4-parameter along-scan fit (position, proper motion; parallax
  not modelled). The fitted proper motion is the photocentre's extra motion that the single-star fit absorbs; it is added to the
  star's proper motion (km/s = 4.74 x mas/yr x d / 1000). The residual variance gives the RUWE proxy
  RUWE^2 = RUWE_0^2 + var / sigma_eff(G)^2 (H4's per-G-band calibration on the 250 pc field; RUWE_0 per G bin from the field).
- Mass: the companion's mass is added to the true mass of the wide orbit (all companions inside the stability limit).
- Photometric mass: the blended G enters the builder's photometric mass (raising it), and so v_circ, g_N and the 5 Msun bound
  (the stage-C bound and the 0.464-4.31 Msun window act on the mock's own blended masses).
- Selection, applied as rejection (a pair whose mock fails is redrawn: orbit, noise, systemic motion and both stars' companion
  draws, up to the host machinery's 25 rounds), so that only companions that survive selection remain:
  cut 7 (RUWE proxy < 1.4, both stars), cut 8 (H4's ipd stand-in: 0.15 <= rho < 1.2 arcsec with Delta G < 4 removed), cut 13
  (resolved companion brighter than G 20 removed), and cut 12 (H4's astrometric detection var / sigma_eff^2 > D_N) ONLY in the two
  registered catalogues used for gamma-hat (samples U and V carry no cut 12). No sample applies an over-luminosity screen, so none
  is modelled. Every cut the host machinery already conditions on (distance window, parallax S/N and consistency, separation,
  mass window, the stage-C velocity bound, and for the catalogues the vtilde-error cut) acts on the mock with companions.
- The 250-500 pc shell uses the 250 pc field's RUWE and proper-motion-error tables at the same G (as H4 did; PROVISIONAL).

## 3. Machinery (imported read-only, never edited)

- r_b by separation: DR4SX1's `sx1_run` (sample U, d < 250 pc, 0.3-100 kAU, its conditioned Newton + noise + perspective mock and
  `rb_fast` against DP8's extended model medians) and DR4UX1's shell window (sample V, 250-500 pc). This lane's mock function is
  `sx1_run.mock_x` copied with three additions (added proper motions per star, added true mass, blended G); with no companion it
  must equal `mock_x` bit for bit (check K1).
- gamma-hat: the frozen pipeline's fit as DR4UG1 and DR4BF1 call it (`cs1_harness.gamma_fit` via `ug1_common.gfit`) on the two
  registered catalogues (7,416 pairs at 250 pc; 13,111 shell pairs), with DR4CS1's conditioned mock (`cs1_mocks.mock_core`, copied
  with the same three additions; K2: bit for bit with no companion) and its vtilde-error cut. Brightness thirds: DR4BF1's
  fainter-star apparent-G terciles (`bf1_common.groups`).
- Model prediction of each number = mean over realisations of [statistic(mock with companions) - statistic(Newton mock)], paired
  (same pairs, same orbit, noise and fit seeds). r_b subsets by RUWE: the companion mock is split by its own RUWE proxy (max of the
  two stars) at DR4BT1's fixed edges 1.0127 / 1.0386, the Newton reference by the data's RUWE (as the data Delta was formed).
- Realisations: R = 32 for the central population, R = 16 for each bracket, corner and twin. Pools use the data's per-bin weights
  (U subsets: DR4SX1's subset sigmas; V subsets: V's all-pair sigmas, PROVISIONAL since UX1 stored only pooled subset numbers).

## 4. The fixed comparison list (data Delta = measured minus its own conditioned Newton reference; statistical errors)

r_b (footing-free):

| # | number | data |
|---|---|---|
| 1 | U close pool 0.3-2 kAU | +0.0377 +- 0.0063 |
| 2 | U mid pool 2-30 kAU | +0.0545 +- 0.0090 |
| 3 | V close | +0.0606 +- 0.0081 |
| 4 | V mid | +0.1071 +- 0.0073 |
| 5 | U clean RUWE third close | +0.016 +- 0.013 |
| 6 | U clean mid | +0.020 +- 0.014 |
| 7 | U top RUWE third close | +0.063 +- 0.008 |
| 8 | U top mid | +0.116 +- 0.016 |
| 9 | V clean close | +0.027 +- 0.015 |
| 10 | V clean mid | +0.064 +- 0.010 |
| 11 | V top close | +0.088 +- 0.011 |
| 12 | V top mid | +0.227 +- 0.015 |

gamma-hat minus Newton (DR4BF1's groups; canonical / alt, each footing separately):

| # | number | canonical | alt |
|---|---|---|---|
| 13 | 250 pc catalogue, all | +0.131 +- 0.046 | +0.145 +- 0.047 |
| 14 | shell catalogue, all | +0.066 +- 0.030 | +0.061 +- 0.029 |
| 15-17 | 250 pc bright / middle / faint third | -0.055 +- 0.062, +0.269 +- 0.086, +0.141 +- 0.084 | -0.012 +- 0.071, +0.283 +- 0.081, +0.093 +- 0.081 |
| 18-20 | shell bright / middle / faint third | +0.093 +- 0.051, +0.164 +- 0.052, -0.047 +- 0.047 | +0.083 +- 0.054, +0.186 +- 0.051, -0.020 +- 0.051 |

Derived (reported, not extra chi2 rows): the rises (U +0.0168 +- 0.0110, V +0.0465 +- 0.0108, combined +0.0318 +- 0.0077); the
combined pools (close +0.0463 +- 0.0049, mid +0.0863 +- 0.0056; UX1's weights 0.62 / 0.38 and 0.39 / 0.61); shell minus 250 pc
(r_b mid +0.0526 +- 0.0116; gamma-hat -0.065 / -0.084, errors added in quadrature). Also reported for information: DR4UG1's
combined gamma excess +0.109 +- 0.047 / +0.102 +- 0.037.

Each comparison's sigma = sqrt(sigma_data^2 + SEM_model^2). chi2 per footing = sum over rows 1-12 and 15-20 (rows 13-14 are
nearly the sums of 15-20 and are left out of chi2); the rows overlap (subsets of the same pairs), so chi2 is diagonal and
information only (no p-value carries a word).

## 5. Populations run, corners

Central; six one-at-a-time brackets (s_f 0.75 / 1.5; mu_P 4.6 / 5.4; g_q -0.5 / +0.5) and two eccentricity brackets; then two
corners: HI = every item at the bracket end that gave the larger combined mid-pool r_b excess in the one-at-a-time runs, LO = every
item at the other end (chosen from model output only, never from data). Ten populations in all.

## 6. Words (per footing; r_b rows are the same on both)

- **STANDARD COMPANIONS REPRODUCE THE EXCESS**: for at least one of the ten populations, every number 1-20 lies within 2 sigma.
- **COMPANIONS FALL SHORT**: the data exceed the HI corner by 3 sigma or more in the combined level (combined close pool, combined mid
  pool, or gamma-hat row 13 or 14) or in the combined rise, and no OVERSHOOT condition holds. The remainder (data minus HI corner,
  and minus central) is reported with its error: that remainder is what a law of gravity could claim.
- **COMPANIONS OVERSHOOT**: the LO corner exceeds the data by 3 sigma or more in one of the same quantities, and no FALL SHORT
  condition holds.
- Otherwise (including both conditions at once): **UNDECIDED**.

## 7. Twins (must bite; a failed twin is printed and the word becomes NO WORD (twin failed), the rule's reading shown as information)

- TW0: s_f = 0. Every model number must equal zero to 1e-12 (the estimators return the Newton mock exactly).
- TW2: s_f = 2 (each star capped at 1). The combined mid-pool r_b excess must be 1.4 to 2.6 times the central one.
- TWm: data row 2 mutated by +5 sigma. The mutated row must fall outside 2 sigma for every one of the ten populations, and the
  central chi2 must rise by at least 16.
- Second path (independent code): the central population's gamma-hat excess on the 250 pc catalogue recomputed with this lane's own
  Kepler solver, own photocentre motion (analytic orbit, least-squares proper motion over the same 70-epoch design written anew),
  unconditioned mocks, and the frozen fit. PASS if within 2 x the combined SEM or 0.03 of the main path, whichever is larger.
- Checks: K1 / K2 identity of the copied mock functions with no companion; K3 the companion fraction and the surviving fraction per
  sample printed.

## 8. Compute and files

`caffeinate -i nice -n 17 python3 -I -B`, at most 5 processes, checkpoints per realisation in the session scratch, compact
JSON / .out outputs in this folder, large arrays never committed. Later changes go in `DEPARTURES.md` (append-only). `RESULT.md`
leads with the word and a plain paragraph.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
