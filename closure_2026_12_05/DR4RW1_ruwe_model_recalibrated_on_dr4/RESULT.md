# DR4RW1 RESULT: a velocity-free RUWE model recalibrated on DR4

Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings. kappa = 1/2 and 5.41
FITTED. Adopts nothing.

The lane is velocity-free: no pair motion was formed or read. The audit PASSES and both planted twins BITE. The model is
therefore blind to the velocity excess. Its validation is not post hoc with respect to that excess. It is post hoc only
in that the earlier lanes' RUWE failures motivated it.

## Words (frozen in FROZEN_CRITERIA.md, commit db06405c6c; validation run once)

- **NOT REPRODUCED.** Where it fails:
  - **Field core (V0).** The lower-bin shares miss tolerance in 5 of 38 G-bin checks, by up to 0.10 at P(R < 1.0386).
    The centre and width re-estimated on the validation half agree within 0.005 / 15 % in only 55 % of 128 cells.
  - **Close-pair core at angle >= 4 arcsec.** Close pairs sit higher than the model: U close 1.0035 vs 0.9981; V close
    1.0103 vs 0.9990. Wide pairs agree: U 1.0079 vs 1.0057; V 0.9941 vs 0.9935.
  - **Blend for candidate pairs.** The missing share below 1.5 arcsec is over-predicted: 0.18 vs 0.78 below 1 arcsec, and
    0.14 vs 0.27 at 1-1.5 arcsec. The ipd shares at 1.5-3 arcsec are under-predicted 2-3x: P(ipd > 0) is 0.58 / 0.38 /
    0.27 observed against 0.31 / 0.12 / 0.11 modelled. The missing share at >= 4 arcsec for close pairs is over-predicted:
    0.077-0.082 vs 0.097-0.104. Wide-pair ipd at 4-10 arcsec is over-predicted: 0.081 vs 0.114, and 0.056 vs 0.075.
- **TAIL FILLED BY MC, MLO.** Each is within tolerance in 98 % of 46 tail bins, with mean gap obs - pred -0.003 and
  +0.007. MHI is within tolerance in 78 % of bins and over-predicts by 0.025 on average.
  - **Field-like tail (M1): fills**, 96 % of bins, gap -0.010.
  - **Core + blend only (M0): "fills" by the frozen 0.01 floor**, 85 % of bins, but under-predicts by +0.022 on average.
    The floor makes this check weak for shares of a few per cent: read the gaps, not only the word.

## 1. Inventory (INVENTORY.md)

- **What the extracts are.** Volume samples, not pair lists.
  - 250 pc extract: 5,013,512 stars with parallax > 3.5 mas, |b| > 10.
  - Shell extract: 21,299,840 stars with parallax > 1.75 mas. It holds the 250 pc extract row for row.
- **Columns.** 16 columns: no n_obs, no astrometric_* quality columns, no ipd_frac_odd_win or harmonic amplitude, and none
  of the flags blended, unreliable_astrometry, quality_flag or duplicated_source.
- **Missing RUWE.** 10.3 % of the shell; 15.9 % inside 250 pc. At G < 17 it is more common for BRIGHT stars: 16.5 % at
  G < 10 against 7.8 % at G 16-17. Those stars also show:
  - **Larger parallax errors**, 1.14-1.35x at fixed G.
  - **ipd = 0 every time.** ipd_frac_multi_peak reads 0 in 100 % of cases, because the integer column has no null marker.
    So a missing-RUWE star passes an ipd cut by construction.
  - **Near neighbours.** 34 % have a neighbour within 2 arcsec, against 7.6 % isolated.
- **New in this lane: missing RUWE goes with DR4's non-single-star solutions.**
  - Of the astrometric-NSS-listed candidate components inside 250 pc, 68 % have NO RUWE. Matched unlisted stars: 6.9 %.
  - Of the missing-RUWE candidate components inside 250 pc, at least 41 % are listed (any table: 42 % listed; 58 % of stars listed in any table lack RUWE).

  The 2,071 missing-RUWE pairs in DR4TIA1's veto table are therefore to a large part astrometric binaries plus close
  blends, not random dropouts. This is read from the columns; the solution-type column that would show it directly is
  not on disk.

## 2. The core against the present proxy (fit half, 1,693,081 isolated field stars; `rw1_fit.out`)

- **Where the proxy comes from.** The present proxy (`ruwe0`, calibration "H4", `cs1_field_250pc_tables.npz`) was
  calibrated on DR4 itself, not on DR3 or a synthetic recipe. It used field stars inside 250 pc already cut to RUWE < 1.4
  and ipd <= 2, with centre and width from their 5 % and 25 % quantiles. Its companion tail was then tuned through c_R
  (3.5 to 42 by G band) to the field's RUWE >= 1.4 fraction.

| G | n | centre c (HSM) | width w | proxy mu / sig | field tail above core, T at 1.15 / 1.25 / 1.4 | missing |
|---|---|---|---|---|---|---|
| 8.0-8.5 | 4,709 | 0.998 +- 0.002 | 0.029 | 0.996 / 0.028 | 0.086 / 0.078 / 0.071 | 0.157 |
| 10.0-10.5 | 19,690 | 1.001 +- 0.002 | 0.029 | 1.002 / 0.029 | 0.118 / 0.106 / 0.096 | 0.151 |
| 12.0-12.5 | 73,320 | 0.999 +- 0.003 | 0.025 | 1.012 / 0.029 | 0.136 / 0.121 / 0.107 | 0.114 |
| 13.5-14.0 | 105,580 | 0.994 +- 0.001 | 0.024 | 1.010 / 0.027 | 0.110 / 0.095 / 0.082 | 0.088 |
| 14.5-15.0 | 126,792 | 1.002 +- 0.005 | 0.028 | 1.013 / 0.030 | 0.088 / 0.075 / 0.063 | 0.073 |
| 15.5-16.0 | 168,389 | 0.993 +- 0.003 | 0.024 | 1.007 / 0.029 | 0.062 / 0.048 / 0.036 | 0.055 |
| 16.5-17.0 | 251,240 | 0.994 +- 0.003 | 0.027 | 0.999 / 0.028 | 0.030 / 0.019 / 0.012 | 0.031 |

- **Centre.** The core sits at 0.993-1.005 for G 6.5-17. The proxy's centre is 0.008-0.020 higher at G 12-15.5, which
  is the quantile method pulled up by the tail.
- **Width.** 0.024-0.036, the same as the proxy's to within 0.005. So the core is NOT wider than the proxy. DR4FM1's
  "narrower everywhere" comes from the tail, the blends and the missing values, not from the core.
- **Field tail.** The excess tail of isolated field stars above the core is 3-14 % at 1.15 and 1-11 % at 1.4. It falls
  toward faint G.
- **What the tail is.** It holds unresolved companions plus everything else that inflates RUWE: neighbours outside the
  extract, calibration noise, colour and variability. It is not a companion fraction.
- **Other dependences.** The core moves by about 0.01 with ecliptic-latitude band (scan coverage stand-in) and with
  distance at G 13-15 (1.022 at 0-150 pc against 0.991 at 350-500 pc). The model uses the |beta| cells; it does not use
  distance.
- **Estimator precision.** The half-sample mode has a scatter of 0.002-0.006 per cell. That scatter drives the KA1 and V0
  failures (section 5).

## 3. The blend response (CHANCE fit half; excess over each star's own isolated cell)

| angle (arcsec) | n | purity | missing excess | ipd > 0 excess | ipd > 2 excess | E(RUWE >= 1.15) | E(RUWE >= 1.4) | physical pairs (information): ipd > 0 / E1.4 |
|---|---|---|---|---|---|---|---|---|
| 0-1 | 6,937 | 0.02 | +0.78 +- 0.01 | +0.95 | +0.92 | +0.62 | +0.44 | 0.95 / 0.60 |
| 1-1.5 | 482 | 0.31 | +0.20 +- 0.02 | +0.69 +- 0.03 | +0.57 | +0.40 | +0.16 +- 0.02 | 0.69 / 0.31 |
| 1.5-2 | 440 | 0.48 | +0.00 +- 0.02 | +0.23 +- 0.02 | +0.11 | +0.16 | +0.11 +- 0.02 | 0.55 / 0.20 |
| 2-2.5 | 425 | 0.64 | -0.01 +- 0.01 | +0.10 +- 0.02 | +0.07 | +0.10 | +0.06 +- 0.02 | 0.35 / 0.09 |
| 2.5-3 | 419 | 0.79 | +0.01 | +0.10 | +0.06 | +0.07 | +0.03 +- 0.02 | 0.23 / 0.05 |
| 3-4 | 868 | 0.97 | +0.00 | +0.08 +- 0.01 | +0.05 | +0.05 | +0.02 +- 0.01 | 0.16 / 0.02 |
| 4-6 | 2,360 | 1.02 | +0.00 | +0.03 +- 0.01 | +0.01 | +0.01 | +0.00 | 0.08 / -0.02 |
| 6-10 | 7,560 | 1.02 | -0.007 | +0.015 +- 0.003 | +0.003 | -0.003 | -0.005 | 0.03 / -0.03 |
| 10-30 | 96,089 | 1.00 | -0.003 | 0.000 | 0.000 | -0.004 | -0.003 | 0.00 / -0.03 |

- **Purity.** Purity is the area-scaled expected number of true chance alignments over the count. Below 1 arcsec the
  "inconsistent parallax" set is 98 % something else: blend-corrupted parallaxes of physical pairs, or duplicates. Its
  numbers in that bin are not a blend calibration.
- **Validation half.** It repeats the fit half within 3 sigma in every angle bin (V1 PASS).
- **dG dependence.** The response depends on dG. At 1-1.5 arcsec, a neighbour 0-4 mag fainter gives a missing excess of
  +0.29 to +0.47, while a brighter one gives about 0. TW2 shows the dependence is real.
- **Where it turns on, against the paper's scales (coordinator's note, PROVISIONAL).**
  - **Missing RUWE.** Turns on below 1.5 arcsec, which matches the 0.7 / 1.1 arcsec windows plus their 1-1.5 arcsec
    surroundings.
  - **RUWE >= 1.4 excess.** Significant to about 2.5 arcsec, which matches the paper's 1.5-2 arcsec BP/RP reach.
  - **ipd > 0 excess.** Reaches about 4 arcsec, which matches the 3.6 arcsec "same window" scale, with a weak +0.015 tail
    at 6-10 arcsec.
  - **The frozen 2-sigma onset rule** found no bin where all three excesses are zero at once: at 10-30 arcsec the
    excesses are small and slightly NEGATIVE, about -0.003.
- **Physical pairs.** At 1.5-3 arcsec physical pairs carry 2-3x the chance-pair ipd > 0 excess, and also a larger RUWE
  excess. Part of that may be the sparse chance cells: at those angles most chance cells fall back to the dG-pooled value,
  which is dominated by faint neighbours. Part may be the companions. This lane cannot tell the two apart.

## 4. What DR4's own detections say (candidate components inside 250 pc; listed = astrometric NSS tables)

- **RUWE quantiles** (5 / 25 / 50 / 75 / 95 %):
  - listed: 0.973 / 1.016 / 1.102 / 1.585 / 6.40;
  - matched unlisted: 0.959 / 0.991 / 1.017 / 1.058 / 2.24.
- **Shares above thresholds.** RUWE >= 1.15: 43 % of listed vs 14 % of matched unlisted. RUWE >= 1.4: 30 % vs 9 %.
  Missing: 68 % vs 7 %.
- **Listed share by RUWE.** 4.6 % at RUWE >= 1.4 (of 7,754); 3.0 % at 1.15-1.4; 1.1 % below 1.15; 41 % among missing
  RUWE. These are lower bounds: the queried id list is not on disk.
- **What the disk prevents.** Periods and mass ratios are not on disk. So the RUWE response to a companion cannot be
  calibrated as a function of orbit size or light ratio. The record's H4 orbit model stays the only such response.

## 5. Known answers and twins

| check | result | detail |
|---|---|---|
| KA1 (model -> synthetic -> refit) | **FAIL** | 35 % of 106 cells within 0.002 / 5 % |
| KA2 (1.5x wider core planted) | PASS | recovered 1.54 |
| KA3 (angles shuffled) | PASS | chi2/dof of the missing excess against a constant falls from 2,408 to 1.15, and of E1.4 from 120 to 0.51 |
| TW1 (core from the UPPER half) | **BITES** | wider in 99 % of 128 cells (median 1.62x); fails V0 in 37 of 38 checks, against 5 of 38 for the real core |
| TW2 (dG shuffled) | **BITES** | dG chi2/dof falls from 15.3 to 1.2 (missing) and from 23.2 to 0.8 (ipd) |
| velocity-free audit | PASS | |
| planted token / planted import | both make it FAIL | |

KA1 POST HOC diagnosis (`rw1_ka1_info.json`; KA1 stays FAIL): the estimator is unbiased (mean dc -0.0004, mean dw/w
-0.5 %) and within 3 bootstrap sigma in 97 % of cells. The frozen 0.002 tolerance was tighter than the half-sample mode's
own scatter of 0.003. The same scatter drives V0's 55 % cell-agreement figure.

## 6. Headline numbers (validation half; `rw1_validate.out`)

**Registered U / V components, share of RUWE >= 1.15 (conditional on RUWE < 1.4).**

| bin | observed | M1 | M0 | MC | MHI | MLO |
|---|---|---|---|---|---|---|
| U close, < 2.5 arcsec, G >= 14.5 | 0.287 | 0.117 | 0.093 | 0.102 | 0.114 | 0.090 |
| V close, < 2.5 arcsec, G < 12.5 | 0.115 | 0.045 | 0.012 | 0.033 | 0.073 | 0.020 |
| U close, 4-10 arcsec, G >= 14.5 | 0.045 | 0.048 | 0.021 | 0.036 | 0.049 | 0.030 |
| U wide, >= 10 arcsec, G < 12.5 | 0.018 | 0.029 | 0.000 | 0.028 | 0.047 | 0.016 |
| V wide, >= 10 arcsec, G 12.5-14.5 | 0.013 | 0.030 | 0.000 | 0.028 | 0.052 | 0.016 |

- **Small angles.** Below 2.5 arcsec every variant under-predicts by 1.5-3x. This is the residual of DR4FM1's failure
  (36 % against 2 %). It now reads 12-29 % observed against 4-17 % for M1, with ipd > 0 at 0.17-0.21 against 0.06-0.17.
  The missing piece is the small-angle blend of physical pairs (section 3).
- **Candidate pairs (no RUWE cut), RUWE >= 1.4 share at >= 4 arcsec.** Close pairs: 0.066-0.100 observed. Wide pairs:
  0.028-0.038. The field-like model M1 gives 0.079-0.128 and 0.053-0.080. MC gives 0.063-0.093 and 0.054-0.064. MLO
  gives 0.036-0.057 and 0.035-0.040.
- **Wide-pair components carry a smaller high-RUWE tail than isolated field stars.** Part of this is the record's own
  selection: cut C4, parallax consistency, removes companions that disturb the parallax, as DR4TIA1 noted. This lane did
  not separate that part.

## 7. What it means downstream (written, not run; directions only)

**RUWE veto rate.** Replacing `ruwe0` with this core and adding the blend and missing terms RAISES a forward model's
RUWE-and-missing veto rate in close, small-angle pairs. The measured contributions: E(RUWE >= 1.4) +0.06 to +0.16 at 1-2.5
arcsec; a missing term of 3-17 % by G in isolation plus +0.20 at 1-1.5 arcsec; and a missing term tied to astrometric
binaries (68 % of listed stars lack RUWE). This moves the model toward the real build's 3,178 RUWE removals, 2,071 of
them missing values.
- **Missing RUWE is a companion veto.** A forward model should treat missing RUWE as partly a companion veto: at least
  41 % of missing-RUWE components are NSS-listed. It is not only a blend term.
- **The proxy's centre.** The proxy's centre was 0.008-0.020 high at G 12-15.5. That shifted the model's low RUWE bins.
  This is the direction of DR4FM1's "lowest RUWE bin 38-40 % in the model against 13-29 % in the data" only in part,
  because that bin also depends on angle.

**The RUWE-third split of the injection audit.** With a blend term, part of the top RUWE third at small angles is filled
by stars lifted by the partner's light, which gives no velocity kick under either reading. A companion population that
spreads evenly would, once the blend term is added, have its top third diluted at small angles by non-companion stars.
The audit's expected companion excess in the top third would then FALL at small angles, not rise. Whether the data's
+0.108 then reads differently is not computed here.

**Calibration failures this removes and leaves.**
- **Removes:**
  - the absent missing-RUWE term;
  - the absent blend term at 1.5-4 arcsec for RUWE (chance-calibrated);
  - the proxy's raised centre;
  - the guessed field tail (now measured on DR4).
- **Cannot remove:**
  - the small-angle (< 3 arcsec) RUWE and ipd behaviour of physical pairs, under-predicted 2-3x;
  - the raised core of close-pair components at 4-10 arcsec (+0.005 to +0.011);
  - the period and mass-ratio shape of any companion population, which needs orbital data;
  - the ipd_frac_multi_peak triggered by the partner itself at 1.5-4 arcsec (DR4TS1's point), modelled here only through
    chance pairs, which under-state it for physical pairs.

**Both readings, equal strength.**
- **Hidden companions.** The record's central (C) and low (LO) populations, added on the measured core plus blend,
  reproduce the high-RUWE tail of close and wide components at >= 4 arcsec. The HI corner over-predicts it by 0.025 on
  average. So the RUWE tail leaves room for C- or LO-like companion rates; an HI-like rate sits above what RUWE shows.
- **A gravity boost.** The same tail is matched by the field-like model M1 with no added population. Wide-pair components
  at >= 4 arcsec show a SMALLER RUWE >= 1.4 share than isolated field stars. So nothing in RUWE marks the wide pairs as
  companion-rich beyond the field. The RUWE data here do not need more companions than the field-calibrated tail.

Neither statement is a velocity result. The registered label stays UNDECIDED.

**Third mechanism: error underestimation** (coordinator's note; the paper's statement, PROVISIONAL). Quoted astrometric
errors are underestimated more at higher RUWE. A pair with high RUWE then scatters more in any error-scaled statistic,
with no companion kick and no boost. Shares of stars in the ranges where the paper says this grows (it gives no threshold):
- U stars: 4.8 % at RUWE >= 1.15, 2.0 % at >= 1.25 (validation half 5.0 % / 2.0 %);
- V stars: 4.7 % / 1.9 %;
- candidate stars before the RUWE cut: 9.6 % at >= 1.4, plus 8.0 % with missing RUWE. The missing values sit with larger
  quoted parallax errors, 1.14-1.35x.

How much this moves a velocity statistic is not computable in a velocity-free lane.

## 8. The model as code

- **Files.** `rw1_model.py` (numpy only) with `rw1_tables.npz` (0.67 MB). The tables hold the core, the isolated shares,
  101 quantiles per cell, the blend excesses with raw values and errors, and the purity.
- **Drop-in.** It replaces the record's `mod.ruwe0(Gb, zr)` at the DR4TR1 core (line 118) and the DR4TD1 library
  (line 105):
```
ruwe = np.sqrt(rw1_model.ruwe0(Gb, zr, colour, beta) ** 2 + exc)            # exc = the caller's companion term, unchanged
ruwe = np.fmax(ruwe, rw1_model.blend_draw(theta_partner, G_partner - Gb, Gb, rng))
miss = rng.random(n) < rw1_model.p_missing(Gb, colour, beta, theta_partner, G_partner - Gb)
p_ipd0, p_ipd2 = rw1_model.p_ipd(Gb, colour, beta, theta_partner, G_partner - Gb)   # ipd reads 0 when RUWE is missing
```
  Alternatively, `sample_star(G, colour, beta, theta, dG, rng, exc=exc)` does all of it. colour (bp_rp) and beta
  (ecliptic latitude, deg) may be None, which gives pooled cells. nobs is accepted and ignored.
- **Caveat.** The small-angle (< 3 arcsec) blend is a lower bound for physical pairs, and the < 1 arcsec bin is not a
  blend calibration (purity 0.02).

## 9. What the disk could not calibrate, and what would (needs the owner's GO; nothing was fetched)

1. **gaia_source columns for the calibration stars.** astrometric_params_solved, visibility_periods_used or
   astrometric_n_good_obs_al, astrometric_excess_noise, ipd_frac_odd_win, ipd_gof_harmonic_amplitude / phase, and DR4's
   `blended`, `unreliable_astrometry`, `quality_flag`, `duplicated_source` and `non_single_star`. With these, the cause of
   a missing RUWE and the blend term could be read directly instead of inferred, and the core could be built against the
   number of observations.
2. **The NSS id list that was actually queried (45,944 ids), plus the NSS orbital columns.** Periods, eccentricities and
   mass functions would calibrate RUWE's response to orbit size, and would turn the lower bounds of section 4 into
   measurements.
3. **All-source neighbours (any parallax, any G) around field calibration stars, not only around 8,769 candidate pairs.**
   This would give isolation against all of DR4. It would also give a pure small-angle chance calibrator from background
   stars far behind the extract, settling the < 3 arcsec blend for physical pairs.
4. **A DR3 cross-match of RUWE for the same stars**, to compare the core and tail between releases.

## 10. Departures, compute, files

- **Departures.** D1, recorded late: the audit matches three short tokens as whole identifiers. No number depends on it.
  No definition changed after the criteria.
- **Compute.** Every stage ran in seconds of CPU on the shell extract.

  | stage | resident memory |
  |---|---|
  | neighbours | 1.08 GB |
  | samples | 1.83 GB |
  | inventory | 1.37 GB |
  | fit | 1.38 GB |
  | checks | 0.98 GB |
  | validation | 1.36 GB |

  Two pre-criteria runs of the sample builder peaked at 2.72 and 2.36 GB, above the 2 GB cap, before it was fixed.
  `memory_pressure` read 30-42 % free before every stage after the criteria, with one wait. Free disk was 161-165 GB.
  work/ (git-ignored) holds 0.71 GB; the inventory's 0.86 GB figure was an over-estimate.
- **Files.**
  - `INVENTORY.md`, `FROZEN_CRITERIA.md`, `DEPARTURES.md`;
  - `rw1_io.py`, `rw1_nbr.py`, `rw1_samples.py`, `rw1_inventory.py` (+ .json);
  - `rw1_lib.py`, `rw1_comp.py`, `rw1_model.py`, `rw1_tables.npz`;
  - `rw1_fit.py` (+ .json / .out), `rw1_checks.py` (+ .json / .out), `rw1_ka1_info.py` (+ .json, post hoc);
  - `rw1_validate.py` (+ .json / .out);
  - `rw1_audit.py` (+ `rw1_audit.out`, `rw1_audit_twin.out`).
