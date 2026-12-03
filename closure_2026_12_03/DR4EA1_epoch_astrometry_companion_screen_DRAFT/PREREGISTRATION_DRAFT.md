# DR4EA1: a per-star hidden-companion screen from Gaia DR4 epoch astrometry -- PRE-REGISTRATION DRAFT

**DRAFT. NOT IN FORCE until the owner approves it in words.** Nothing here is adopted. Nothing here edits a frozen file
(`PREREGISTRATION_DR4.md`, its amendments, the frozen pipeline `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`, DP8's
`dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py`, the builder, the outcome map, any lane's criteria, or the
DR4CS1 draft). No epoch data, no DataLink product, no TAP query and no data-file byte was fetched for this draft; the
only network use was 28 reads of documentation pages and bulk size listings (`fetch_log.tsv`, `INVENTORY.md`). The
power script reads only the 250 pc catalogue's non-velocity columns. kappa = 1/2 FITTED; footings never pooled; not
theory closed. No sentence here says the 2026-12-02 data confirm, support or rule out a theory.

**Result first.** In the planning model the screen **cannot separate Newton from a 10 % boost at 3 sigma**, on the
250 pc sample or in a 250-500 pc shell of 12,000 or 18,000 pairs. It keeps about 90 % of pairs but removes only about
13-29 % of the companion-induced excess, because the companions that bias wide-pair velocities most sit at 30-1,000 AU
(P of 150-40,000 yr), beyond what 66 months of Gaia astrometry can see at 100-500 pc. Statistical separations stay where
they are without a screen (r_b: 3.7 sigma at 250 pc, 4.7 sigma in an 18,000-pair shell; gamma-hat: at most 2.4 sigma).
With the predicted residual companion term on the Newton side, the separation falls to between -1.4 and +1.3 sigma for
1.10 (multiplicity x 1.0 and x 0.5). What would separate them: a residual companion term known to about +-0.005 in r_b,
which needs the 30-300 AU band cleaned (high-resolution imaging of the low-acceleration pairs, Gaia DR5's 10.5-yr baseline,
which extends the acceleration reach about 2.2 times in separation), not more pairs (section 5.4).

---

## Plain-words summary for the owner (one page)

1. DR4 publishes every star's individual Gaia position measurements (`epoch_astrometry`, about 60 per star over 66
   months). They are not in the public bulk files; ESA serves them per star through its DataLink service, or as a whole
   (75 TB) by SFTP on request. For our stars the data are small: about 1-3 GB for the 14,832 catalogue stars.
2. Proposal: fit each star's positions three ways (straight line, line plus acceleration, plus jerk) and flag a star if
   the acceleration, the jerk, or the scatter left over is larger than field stars of the same brightness, colour and
   scan pattern allow, at a false-alarm rate fixed now (3 % per star). Drop a pair if either star is flagged.
3. Thresholds come only from field stars (not in any candidate pair). The screen is tested on known multiples (DR4's
   binary tables, the pairs cut 12 removed, stars whose motion changed between DR3 and DR4) and on synthetic companions
   injected into real field-star data, before any pair velocity is opened.
4. Then the frozen pipeline's gamma-hat and the registered r_b are computed on pairs whose two stars both pass: on the
   250 pc sample (POST HOC, because that sample has been seen; information only) and on the new 250-500 pc shell
   (registered in advance, DR4CS1's words).
5. Honest power (section 5): the screen sees companions at P of about 0.3 to 200 years. It does not see the 30-1,000 AU
   companions that, in a literature multiplicity model, carry most of the bias. It removes about a fifth of the
   companion excess. It cannot decide a 10 % boost; it can still test the bare law's level and say how much of the
   excess sits in companions with P below about 200 yr.
6. Cost: one DataLink campaign of about 0.25 million stars per sample (15-45 GB transferred, a few hours, 2 connections),
   plus 10-20 GB of selective bulk reads. A new GO line (section 6). If ESA requires a login for DataLink, you log in
   yourself.
7. Decisions only you can make: section 8 (recommendations: FAR 3 %; run the 250 pc screen as POST HOC information first;
   in the shell, the screened set as a registered secondary beside DR4CS1's C1, not the primary).

---

## 0. Status and order of steps

| step | what | who / gate |
|---|---|---|
| S0 | this draft | owner reads |
| S1 | owner's words on section 8; criteria file (this text, blanks filled) committed alone | owner |
| S2 | leak audit: grep every lane since 12-02 for any per-star epoch, DataLink or `spurious_signal` read of catalogue stars (none known) | lead |
| S3 | owner's GO line, phase A (section 6) | owner |
| S4 | fetch phase A: field calibration + injection set + positive-control stars + 250 pc catalogue stars; sealed pair velocities stay sealed | lane |
| S5 | K checks, null calibration (section 1.3), positive controls (2.1), injection map (2.2), twins (2.3); all committed with hashes before any pair statistic | lane, no velocity |
| S6 | residual-companion template H4-EA from the injection map and the literature population of section 5.1 (fixed now) committed | lane, no velocity |
| S7 | 250 pc POST HOC run (section 3.2), information only | lane |
| S8 | shell: only after DR4CS1 is frozen and its base extract fetched; GO line phase B; same S4-S6 on shell field stars; then section 3.3 | owner, lane |

---

## 1. The detector

### 1.1 Data per star

From `epoch_astrometry` (DataLink `EPOCH_ASTROMETRY`): for each FoV transit, the AF1-AF9 entries of `centroid_pos_al`,
`centroid_pos_error_al`, `obs_time_tcb`, `scan_pos_angle`, with `used_by_agis_al` true; the per-transit
`obs_time_bary_corr`, `parallax_factor_al`. SM entries are never used (ESA: SM errors underestimated, "strongly
recommended not to use SM centroids"). Per transit: w_k = inverse-variance mean of the used AF entries;
sigma_k from `centroid_pos_error_al` combined the same way (the AGIS source excess noise is NOT added: it would absorb a
companion's signal); theta_k = mean scan angle of the used entries; t_k = barycentric time (TCB + correction) in years
from J2017.5. A star with fewer than 20 usable transits is NOT EVALUABLE and its pair is excluded (counted, reported).

### 1.2 Statistics (fixed now)

Weighted least squares of w_k on the model of ESA's documentation eq. 4.144:
w = sin(theta) a0 + cos(theta) d0 + t sin(theta) mu_a + t cos(theta) mu_d + f_w plx [5p]
  + (t^2/2)(sin(theta) g_a + cos(theta) g_d) [7p] + (t^3/6)(sin(theta) j_a + cos(theta) j_d) [9p].

- **D1** = chi2(5p) - chi2(7p): acceleration, 2 dof.
- **D2** = chi2(7p) - chi2(9p): jerk, 2 dof.
- **D3** = chi2(9p): residual excess (orbits with P below about 6 yr), nu = N_transits - 9 dof.

No periodogram is fitted here (ESA's `astro_circ_freq_fap` is read and reported as information only). The first-half
vs second-half proper-motion difference is not used: it carries the same information as D1 (INVENTORY 3.2).

### 1.3 Null calibration, from field stars only

**Field stars**: stars with epoch data that are not a component of any candidate pair (the builder's cut-6 survivors,
any distance), pass RUWE < 1.4 and `ipd_frac_multi_peak` <= 2 by themselves, and lie in the same distance range as the
sample (25-250 pc for phase A, the shell for phase B). **Cells**: G in 0.5-mag bins; BP-RP in 0.5-mag bins; number of
usable transits (< 40, 40-59, 60-79, >= 80); scan geometry: `scan_direction_strength_k2` terciles of the field. Cells
with fewer than 500 field stars merge first in BP-RP, then in G. In each cell, k_i = median(D_i over field stars) /
median(chi-square_dof) (for D3, each star's own nu). The median, not a tail quantile, sets the scale, so real binaries in
the field barely move it (planning model: k = 1.13 / 1.05 / 1.01).

### 1.4 Threshold and the meaning of "passes"

A star is **flagged** if D1 / k1 > chi2_2 upper quantile at p, or D2 / k2 > the same, or D3 / k3 > chi2_nu upper
quantile at p, with **p = FAR / 3 and FAR = 3 % per star** (primary, section 8 O1; 0.3 %, 1 % and 10 % printed as
information). A star **passes** if it is not flagged and not NOT EVALUABLE; a pair passes if both stars pass. The fraction
of field stars flagged is printed per cell; it exceeds FAR because the field contains real binaries (planning model:
8.9 % at FAR 3 %). **No threshold, cell edge or FAR may be chosen or changed using any pair velocity, vtilde, r_b or
gamma.**

---

## 2. Validation before any pair velocity is used (S5)

### 2.1 Positive controls (pass marks fixed now)

| control | set | pass mark |
|---|---|---|
| P1 | stars in `nss_acceleration_astro` (validated 10p accelerations; same G and distance cells as the sample) | flagged fraction >= 0.70 |
| P2 | stars in `nss_two_body_orbit` with an astrometric orbit and P < 5 yr | flagged fraction >= 0.70 |
| P3 | components of the pairs that cut 12 removed (all tables; DR4HC1 H4's 560 pairs) | flagged fraction >= 3 x the field's flagged fraction in the same cells |
| P4 | stars with DR4PMA1 S > 3 (`pma1_stars.npz`), field and catalogue | flagged fraction >= 2 x the field fraction at matched G |
| P5 | false-alarm sanity: flagged fraction of field stars, all cells | between FAR and FAR + 0.25; outside, STOP (calibration fault) |

If any of P1-P4 fails, every later word becomes **UNDECIDED (screen control failed)**; the numbers are still printed.

### 2.2 Injection into real field-star epoch data

From a fixed random injection set of 50,000 field stars (seed fixed in the criteria), add to each w_k the AL projection
of a photocentre orbit, -(B - beta) r_rel(t_k) projected on theta_k, for companions on a grid: m2 in {0.01, 0.02, 0.05,
0.1, 0.2, 0.5} Msun, dark (beta = 0) and main-sequence (beta from the pipeline's M_G(M)); P in 13 log-spaced values from
0.1 to 1,000 yr; e = 0 and e uniform 0-0.8; isotropic orientation; 50 stars per cell per G bin. Output: the detection
probability map P_det(m2, P, G, d) at the registered FAR, and the bias of the 5p proper motion for each injection. The map
must agree with the planning grid (`ea1_sensitivity.out`) within a factor of 2 in m50 at P = 1-30 yr; if not, the
planning numbers are replaced by the injection map everywhere (rule fixed now) and the change is reported.

### 2.3 Twins (each must bite)

- **T1 shuffled times**: for injected companions with P >= 30 yr that D1 or D2 flags, permute the transit times among
  transits (keeping scan angles). The D1-or-D2 flag rate must fall to <= 2 x (FAR / 3); D3 may rise. Bites if the drop
  happens; fails otherwise.
- **T2 planted acceleration**: add a pure acceleration of 5 sigma_g (2-D) to 1,000 field stars; D1 must flag >= 90 % and
  the median fitted |g| must lie within 10 % of the planted value.
- **T3 code mutation**: swap sin and cos of theta in the model; check K1 must FAIL.
- **K1 reproduction**: for 1,000 field stars the 5p fit reproduces `all_source_astrometry` pmra, pmdec, parallax with
  median |difference| / stated error <= 0.2 (ESA says the epoch data reproduce the AGIS solution); else STOP.
- **K2 coverage**: `all_source_flags.has_epoch_astrometry` true for every pair component; missing stars listed.
- **K3 hashes**: frozen pipeline (sha256 7c884e0e...), DP8 code, criteria, field tables, injection map, H4-EA.

---

## 3. The test it enables

### 3.1 Statistics (unchanged registered tools; footings never pooled)

(a) gamma-hat: the frozen pipeline run unchanged on the subset CSV (canonical and alt), its own sigma_fit. (b) r_b: DP8's
seven bins and their inverse-variance weighted mean. Predictions: Newton + per-pair noise + perspective (DR4NZ1 machinery,
as DR4HC1 / DR4BT1 used it) on exactly the passing pairs, plus **H4-EA**, the companion term that survives the screen,
computed by passing the literature population of section 5.1 through the injection map (fixed at S6 before any pair
velocity, with the x 0.5 and x 1.5 multiplicity variants printed).

### 3.2 The 250 pc sample: POST HOC, information only

Every table carries the label **POST HOC (sample seen 2026-12-02)**. Rows: R (the registered 7,416), E (both stars pass),
E-complement, E x (DR4BT1 RUWE terciles), E x (DR4HC1 over-luminosity flag). For each: both statistics, both footings,
measured minus (Newton + noise), minus (Newton + noise + H4-EA), the bare-law prediction (ARA5 M1, Arm A), 1.10 and
1.137. Words are printed from the DR4CS1 table (section 3.3) with the prefix "POST HOC:"; **they carry no verdict weight
and do not change the registered label (UNDECIDED on both footings).**

### 3.3 The shell (registered in advance)

The sample, cuts, statistics, sealing, mocks and word table are DR4CS1's (`closure_2026_12_03/DR4CS1_clean_sample_preregistration_DRAFT/PREREGISTRATION_DRAFT.md`,
sections 1-4), unchanged. This draft adds one clean set: **E = R + both stars pass this screen**, and **E1 = C1 + E**.
For E and E1, "x" is the measured statistic and the reference is H0 + H4-EA (H4-EA replaces DR4CS1's H4 for these sets);
sigma_comp = H4-EA / 2 on the Newton side, as DR4CS1 section 4.1. The words, in DR4CS1's order of evaluation (guard zone
gamma-hat > 1.23: NO VERDICT; sub-Newton: PIPELINE OR SAMPLE FAULT):

| word | condition (per footing, per statistic) |
|---|---|
| NEWTONIAN IN THE SHELL | x - (H0 + H4-EA) < 2 sigma_tot and H1a - x >= 3 sigma_tot |
| BELOW THE SMALL BOOST | H1b - x >= 3 sigma_tot, but not the row above |
| ABOVE NEWTON | x - (H0 + H4-EA) >= 3 sigma_tot, and none of the next three |
| TONIGHT'S SIZE REPLICATED | x - (H0 + H4-EA) >= 3 sigma_tot and \|x - H1b\| < 2 sigma_tot and H2 - x >= 3 sigma_tot |
| SMALL BOOST, SMALLER THAN TONIGHT'S | x - (H0 + H4-EA) >= 3 sigma_tot and H1b - x >= 3 sigma_tot |
| BARE-LAW SIZE | x - (H0 + H4-EA) >= 3 sigma_tot and \|x - H2\| < 2 sigma_tot and x - H1b >= 3 sigma_tot |
| UNDECIDED | every other case |
| **UNDECIDED (no power)** | DR4CS1's G-twin-B fails on E, or the planned separation H1a - (H0 + H4-EA) is below 3 sigma_tot before unsealing (expected, section 5) |
| **UNDECIDED (screen control failed)** | any of P1-P4 fails |
| **NOT EVALUABLE** | fewer than 1,000 pairs in E |

Overall word per footing, statistics disagreeing, footings differing: as DR4CS1 section 4.2. Primary set: owner's choice
(section 8 O6; recommendation: C1 primary as in DR4CS1, E and E1 registered secondaries).

---

## 4. What the screen is expected to see (from `INVENTORY.md` and `ea1_sensitivity.out`)

Detected with probability >= 0.5 at FAR 1 %: dark companions of 0.01-0.08 Msun at a = 1-10 AU (P about 1-40 yr) at
100-400 pc; 0.05-0.75 Msun at a = 30 AU (P about 150-200 yr); nothing at a >= 100 AU. RUWE < 1.4 alone needs 3-10 times
more mass at a = 10 AU and sees nothing at 30 AU beyond 100 pc. Companions biasing a star's 66-month motion by more than
0.03 km/s include dark 0.01-0.05 Msun companions at every a from 3 to 1,000 AU. The blind band is a = 30-1,000 AU (and
near-twin luminous companions at any a; and the unseen mass of short-period companions).

---

## 5. Power (planning model; `ea1_power.py`, output `ea1_power.out` / `ea1_power.json`; no pair velocity read)

### 5.1 Model (all PROVISIONAL inputs, cited from memory)

Each catalogue star (8 replicas) gets an inner companion with probability rising linearly from 0.27 at 0.40 Msun (M
dwarfs; Winters et al. 2019) to 0.46 at 1.0 Msun (Raghavan et al. 2010); periods log-normal (log10 P[d] 5.03 +- 2.28,
Raghavan et al. 2010) for M1 >= 0.6, separations log-normal (log10 a[AU] 1.0 +- 1.2; Janson et al. 2012, Winters et al.
2019) below; mass ratio flat 0.05-1; e flat 0-0.8 above P = 12 d; kept only if a < 0.2 x the pair's projected separation.
Each companion's 66-month epoch astrometry is simulated (`ea1_engine.py`: 60 transits in 24 visibility periods, noise
set by DR4's own stated proper-motion errors x 0.92 x 1.15), giving the bias of the 5p proper motion, RUWE, D1-D3, and
the mass the photometry would assign. Registered cuts modelled: RUWE < 1.4; `ipd_frac_multi_peak` <= 2 as 0.15-1.2 arcsec
with Delta G <= 4; cut 12 as D1 or D2 > 30, a 10-sigma D3 at P < 8 yr, or an RVS SB1 (G < 12, P < 3 yr, K1 > 3 km/s); cut
13 as resolved at >= 0.7 / 1.5 / 3 arcsec for Delta G <= 3 / 6 / any, G2 < 20. The RV screen (cut 10) is not modelled.
Pair velocity: a Newtonian projected orbit (thermal e) scaled by the true masses, plus each star's 5p bias, divided by the
circular speed from the photometric masses; r_b is DP8's median ratio over the same pairs; the gamma proxy is 0.137 x
(companion r_b in the low-acceleration third) / (declared-shape 1.137 r_b in that third). Shell: each pair moved to a
volume-uniform distance in 250-500 pc and kept if G < 17 and parallax S/N >= 40 (2,963 of 7,416 survive; no 1/Vmax
weighting, so the real shell is heavier than this model).

**Checks of the model (information, not tuned).** The modelled companion-related cuts remove 37.7 % of pairs (x 0.5:
19.8 %; x 1.5: 53.2 %); the real build lost 32.0 % at those cuts (13,141 -> 8,932 in the G8 cut flow, counts only, part of
it blends and chance pairs). The model's companion r_b in the cleanest RUWE third is +0.049 (x 1.0) and +0.025 (x 0.5);
the measured value there (POST HOC, DR4BT1) is +0.010 +- 0.015 above Newton + noise, and the measured excess over all
pairs is +0.041. So the x 1.0 model over-predicts the velocity effect in clean pairs by about 2.6 sigma; the x 0.5 model
is within 1 sigma. Absolute residuals below are therefore uncertain by about a factor of 2. The fraction removed is the
more robust number: it is set by where companions sit in separation.

### 5.2 Fractions (canonical; x 1.0 model; `ea1_power.out`)

| sample | screen (FAR) | pairs passing | companion r_b before -> after | removed | gamma proxy before -> after |
|---|---|---|---|---|---|
| 250 pc | 0.3 % | 0.966 | +0.063 -> +0.055 | 13 % | +0.115 -> +0.103 |
| 250 pc | 1 % | 0.948 | +0.063 -> +0.051 | 18 % | +0.115 -> +0.096 |
| 250 pc | **3 %** | **0.913** | **+0.063 -> +0.049** | **22 %** | **+0.115 -> +0.090** |
| 250 pc | 10 % | 0.806 | +0.063 -> +0.045 | 28 % | +0.115 -> +0.086 |
| shell | **3 %** | **0.899** | **+0.129 -> +0.105** | **18 %** | +0.259 -> +0.196 |
| 250 pc, x 0.5 | 3 % | 0.928 | +0.027 -> +0.019 | 29 % | +0.056 -> +0.041 |
| shell, x 0.5 | 3 % | 0.922 | +0.059 -> +0.044 | 25 % | +0.118 -> +0.089 |

Mass-deficit part of the companion r_b (unseen companion mass, not removable by any astrometric screen): about a quarter
(+0.012 of +0.049 after the screen at 250 pc). Of the registered survivors with a companion, the screen at FAR 3 % flags
34 % of those with a < 1 AU, 35 % at 1-30 AU, 13 % at 30-300 AU and 8 % beyond 300 AU; after the screen, 7.0 % of passing
250 pc pairs still hold a 30-300 AU companion (12.2 % in the shell).

### 5.3 Errors and separations (anchored exactly as `cs1_power.py`)

sigma_fit = 0.0475 sqrt(2,476 / N_low); weighted r_b error = 0.0092 sqrt(7,416 / N); sys floor 0.020 on gamma; r_b
Newton + noise +0.004; declared-shape r_b for 1.10 / 1.137: +0.040 / +0.054 at 250 pc, +0.033 / +0.045 in the shell
(`cs1_power.out`). "w/ res" = (H - Newton - resid) / sqrt(sigma^2 + (resid/2)^2), DR4CS1's convention. "perfect" = a
screen that removes every companion at the same pair loss.

| sample | screen | N | sigma_fit | z gamma 1.10 / 1.137 | w/ res | sigma r_b | resid r_b | z r_b 1.10 / 1.137 | w/ res |
|---|---|---|---|---|---|---|---|---|---|
| 250 pc (POST HOC) | registered | 7,416 | 0.048 | 1.9 / 2.7 | -0.2 / 0.3 | 0.0092 | +0.063 | 3.9 / 5.4 | -0.8 / -0.4 |
| 250 pc (POST HOC) | EA 3 % | 6,772 | 0.050 | 1.9 / 2.6 | 0.1 / 0.7 | 0.0096 | +0.049 | 3.7 / 5.2 | -0.5 / 0.0 |
| 250 pc (POST HOC) | perfect | 6,772 | 0.050 | 1.9 / 2.6 | 1.9 / 2.6 | 0.0096 | 0 | 3.7 / 5.2 | 3.7 / 5.2 |
| 250 pc, x 0.5 | EA 3 % | 6,884 | 0.049 | 1.9 / 2.6 | 1.0 / 1.7 | 0.0095 | +0.019 | 3.8 / 5.2 | 1.3 / 2.3 |
| shell 18,000 | registered | 18,000 | 0.035 | 2.5 / 3.4 | -1.2 / -0.9 | 0.0059 | +0.129 | 4.9 / 6.9 | -1.5 / -1.4 |
| shell 18,000 | EA 3 % | 16,186 | 0.037 | 2.4 / 3.2 | -0.9 / -0.5 | 0.0062 | +0.105 | 4.7 / 6.6 | -1.4 / -1.2 |
| shell 18,000 | perfect | 16,186 | 0.037 | 2.4 / 3.2 | 2.4 / 3.2 | 0.0062 | 0 | 4.7 / 6.6 | 4.7 / 6.6 |
| shell 18,000, x 0.5 | EA 3 % | 16,601 | 0.037 | 2.4 / 3.3 | 0.2 / 0.8 | 0.0061 | +0.044 | 4.7 / 6.7 | -0.7 / -0.1 |
| shell 12,000 | EA 3 % | 10,791 | 0.046 | 2.0 / 2.8 | -0.9 / -0.5 | 0.0076 | +0.105 | 3.8 / 5.4 | -1.4 / -1.2 |

Negative "w/ res" values mean the predicted residual companion term is larger than the boost signal itself.

### 5.4 Plain reading, and what would decide a 10 % boost

- **gamma-hat cannot separate Newton from 1.10 at 3 sigma in any row, even with a perfect screen** (best 2.4 sigma, shell
  18,000). Its statistical error is the limit, not the screen.
- **r_b separates Newton from 1.10 at 3.7-4.7 sigma statistically, with or without the screen**, but only if the
  companion contribution were zero or exactly known. With the residual companion term the model predicts after the screen
  (+0.019 to +0.105 in r_b), the separation is -1.4 to +1.3 sigma. For 3 sigma on 1.10 the residual must be known to about
  +-0.005 in r_b, i.e. the screen would have to remove about 90 % of the companion effect. This screen removes 13-29 %.
- **The shell makes the companion term larger, not smaller** (companions are harder to see and to resolve at 250-500 pc:
  about twice the 250 pc residual in this model). A larger volume adds pairs but not cleanliness.
- What could reach the 30-300 AU band, rough numbers (PROVISIONAL):
  - **Gaia DR5** (10.5-yr baseline): sigma_mu falls as T^-1.5 (about 2.6 times), sigma_g as T^-2.5 (about 5 times), so
    the acceleration reach grows about 2.2 times in separation (30 -> about 70 AU at 250 pc) and orbits to P of about
    80 yr are fitted. It still misses 100-1,000 AU. A DR5 screen might remove roughly 40-60 % (not computed here).
  - **High-resolution imaging** (adaptive optics or speckle, 0.05-1 arcsec, Delta mag about 5-7) of both components of
    the 2,000-2,500 low-acceleration pairs: resolves luminous companions at 12-250 AU at 250 pc; misses white dwarfs and
    brown dwarfs. Several hundred telescope hours; outside Gaia.
  - **Radial velocities at 50-100 m/s** of both components of a few hundred low-acceleration pairs: give the third velocity
    component (tighter per-pair vtilde) and catch P < about 30 yr companions; they cannot see the drift of a P > 1,000 yr
    companion (about 1-2 m/s per year). They help the statistics more than the contamination.
  - **An acceleration-differential control**: the companion term measured in the high-acceleration third (where the
    declared boost is near zero) after the screen, transferred to low acceleration with the template's v_circ scaling. It
    needs no new data but rests on the template's shape; offered as owner option O9, not proposed.

---

## 6. Data request and the GO line

ESA serves `epoch_astrometry` only through DataLink (or SFTP on request); the bulk repository does not hold it
(`INVENTORY.md` section 1). Sizes: 579 bytes per transit row in ESA's serialisation, 35-58 kB per star; DataLink output
assumed 1.5-3 times larger (PROVISIONAL). The per-request limit for large samples is described on ESA's archive help pages
(not read; DR3's was 5,000 ids per request, PROVISIONAL).

| item | route | stars | estimate |
|---|---|---|---|
| A1 250 pc catalogue components | DataLink `EPOCH_ASTROMETRY`, DATAMODEL_GAIA | 14,832 | 1-3 GB transferred, 3 requests |
| A2 positive-control stars (P1-P4, same distance range) | DataLink | about 20,000 | 1-4 GB |
| A3 field calibration + injection set (ids from the W1 extract / `pma1_stars.npz`, 25-250 pc, \|b\| > 15, cells of section 1.3) | DataLink | 200,000 (injection subset 50,000) | 10-35 GB, 40 requests |
| A4 information columns: `spurious_signal` (`astro_n_obs`, `astro_circ_freq`, `astro_circ_freq_fap`, scan-angle fields), `all_source_flags.has_epoch_astrometry`, `all_source_astrometry` transit counts and `scan_direction_strength_k1..k4` | bulk Parquet, DR4BLK1's page-selective reader | the A1-A3 stars | 5-20 GB read, under 0.5 GB kept |
| B1-B4 | the same for the shell's components and shell field stars (after DR4CS1's base extract exists) | about 36,000 + 200,000 | 15-45 GB |

Kept on disk: raw epoch rows for pair components, positive controls and the injection subset (under 10 GB per phase);
for the rest of the field only the per-star results table (about 200 bytes per star). Every DataLink response hashed in
the manifest. Hours: unknown service speed; planning 2-6 h per phase (PROVISIONAL).

**The exact lines for the owner to approve (only after S1-S2; phase B only after DR4CS1 is frozen):**

> GO DR4EA1 PHASE A: DataLink EPOCH_ASTROMETRY (DATAMODEL_GAIA) from the ESA Gaia archive for the 14,832 catalogue
> stars, about 20,000 positive-control stars and 200,000 field stars at 25-250 pc chosen by the section 1.3 cells
> (seed in the criteria); page-selective bulk reads of spurious_signal, all_source_flags and all_source_astrometry
> columns for those stars from ESA's bulk files; at most 2 connections; transfer cap 60 GB; about 6 hours; under 15 GB
> kept; the catalogue's velocity column is not opened before the S5 and S6 outputs are committed; every 250 pc number is
> labelled POST HOC.

> GO DR4EA1 PHASE B: the same for the DR4CS1 shell's candidate components and 200,000 shell field stars; at most 2
> connections; transfer cap 60 GB; the shell velocity column stays sealed until DR4CS1's S8 checks and this draft's S5-S6
> pass.

If DataLink requires an archive login for samples of this size, the owner logs in himself; no password is handled by
the lane. If the DataLink route is refused or rate-limited (ESA returned HTTP 429 on release day), the lane stops and
reports; the SFTP route is a request the owner makes to the Gaia Helpdesk.

---

## 7. Not allowed after the data arrive, and what must be reported

**Not allowed:** changing FAR, a cell edge, the minimum transit count, the AF / SM choice, the weighting, the model
columns, the pass marks of P1-P5, the injection grid or the literature population behind H4-EA; adding a statistic (a
periodogram, a RUWE-like ratio) and reading it as a result; choosing among FARs after seeing r_b or gamma; dropping
stars by hand; re-running with another seed for a better number; pooling footings; pooling the 250 pc sample with the
shell; promoting any 250 pc number from POST HOC.

**Must be reported, whatever the result:** K1-K3, P1-P5 and T1-T3 outcomes; the k scales and flagged fractions per cell;
the injection map; H4-EA at x 0.5 / 1.0 / 1.5; counts (stars without epoch data, NOT EVALUABLE stars, pairs lost to the
screen) for every set; both statistics on both footings for R, E, E1 (and C1, C2 from DR4CS1); every sigma term; every
distance to every hypothesis; the 250 pc rows with their POST HOC label; the information columns from `spurious_signal`
cross-tabulated with the flags; every departure, dated; the transfer log.

---

## 8. Decisions only the owner can make

| # | decision | options | recommendation and one-line reason |
|---|---|---|---|
| O1 | false-alarm rate per star | 0.3 %, 1 %, 3 %, 10 % | **3 %.** It removes 22 % of the modelled excess for 9 % of pairs; 10 % adds 6 points for twice the loss |
| O2 | run phase A (250 pc) at all | yes, as POST HOC information / no | **Yes.** It is cheap (about 15-40 GB) and validates the screen on real data before the shell |
| O3 | positive-control pass marks | as section 2.1 / other | **As written.** They are set before any data and P5 stops a calibration fault |
| O4 | residual-companion term | H4-EA from the literature population (x 1.0) with x 0.5 / x 1.5 printed / a different source table | **x 1.0 central, band printed.** The x 1.0 model over-predicts the clean third, but changing it now would use seen velocities |
| O5 | raw field data kept | injection subset only / everything | **Injection subset only.** The per-star table is enough to rebuild every number |
| O6 | role of E in the shell | primary / registered secondary / information | **Registered secondary beside C1.** Power shows it adds little cleanliness |
| O7 | include a DR5 epoch-astrometry extension in the DR5 pre-registration (DOI 10.5281/zenodo.24764094 is frozen; this would be a new filing) | yes / no | **Yes, as a new filing before DR5.** DR5 roughly doubles the separation reach |
| O8 | archive login if DataLink needs it | owner logs in / stop | **Owner logs in**, or the lane stops; the lane never handles a password |
| O9 | acceleration-differential control (section 5.4) | register as a secondary / no | **No for now.** It rests on the template's shape, which the 250 pc data already strained |

---

Files in this folder: `INVENTORY.md` (phase 1), `PREREGISTRATION_DRAFT.md` (this), `ea1_engine.py` (planning simulator),
`ea1_sensitivity.py` / `.out` / `.json` (detection grid), `ea1_power.py` / `.out` / `.json` (power), `ea1_listing_summary.py`
/ `.out` / `.json` (bulk sizes), `ea1_fetch_listing.py`, `fetch_log.tsv`, `fetched/` (saved documentation pages and size
listings).
