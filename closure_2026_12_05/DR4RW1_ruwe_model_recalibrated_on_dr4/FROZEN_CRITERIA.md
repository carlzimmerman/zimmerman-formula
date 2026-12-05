# DR4RW1 FROZEN CRITERIA: a velocity-free RUWE model recalibrated on DR4

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing. Written after `INVENTORY.md` (commit f18ad465de) and before any RUWE statistic of a fit or validation
sample was computed.

**Seen before this file:**
- the missing-RUWE rates by G and by nearest-neighbour separation;
- the ipd = 0 reading of missing-RUWE stars;
- the counts of every sample;
- that U and V carry RUWE < 1.4 and ipd <= 2;
- that inconsistent-parallax close pairs exceed area scaling below ~4 arcsec.

**Not seen before this file:** no RUWE quantile, share or mode of any sample.

The coordinator's information note of 2026-12-05 was received before this file. It reports the DR4 validation paper,
PROVISIONAL: window sizes 1.1 / 0.7 arcsec; BP/RP affected to 1.5-2 arcsec; 3.6 arcsec "close"; and error
underestimation growing with RUWE. Those scales are used only as information lines (section 7); they set no threshold
here.

## 0. The velocity-free rule
- No script of this lane may form a pair's relative proper motion, a relative velocity or a scaled velocity, or read any
  column or file derived from one. Excluded by name: vtilde, r_b, gamma, v_perp, R_chance, stage F, the record's sample
  loaders and mock libraries.
- Proper motions of single stars are not read at all: no cut this lane applies needs them.
- The record's companion excess is re-implemented here from its RUWE part only. Copied without change:
  - the population draw from `tr1_core.draw_companions`;
  - `cs1_h4.relative_orbit_fit` residual variance;
  - `mg_of_mass_ext` with the pipeline's M_G(mass) cubic;
  - `sig_eff` with c_R from `cs1_h4_calib.json` and the median DR4 per-axis proper-motion ERROR table of
    `cs1_field_250pc_tables.npz`, an error scale and not a motion.

  The photocentre motion that function also returns is discarded unread. No module of the record is imported.
- `rw1_audit.py` enforces the rule, on every `.py` file in the lane folder:
  - **Token check.** It fails if any of these tokens appears: vtilde, v_perp, vperp, r_b, rb_stat, gamma, dmuE, dmuN,
    pmra, pmdec, radial_velocity, R_chance, Xc, stage_F, transformed2, fa2_lib, td1_lib, tr1_core, cs1_h4, cs1_harness,
    cs1_mocks, wide_binary_pipeline, ts2_lib, fm1_lib.
  - **Import check.** It fails if any import is outside the allow-list: numpy, scipy, astropy, the standard library, and
    the lane's own `rw1_*` modules.
  - **Twin.** A copy of one lane script with one planted token is written under `work/`. The check run on it MUST fail.

## 1. Samples (definitions in `rw1_io.py`, `rw1_samples.py`, `rw1_inventory.py`, committed with the inventory)

- **Star table.** The shell extract's stage A, 21,299,840 stars.
- **Evaluable stars.** G < 17, |b| > 14.5. Nearest and second-nearest OTHER extract star within 30 arcsec, from
  `rw1_nbr.py`.
- **Base cuts.** |b| > 15, G < 17, parallax/error >= 40, parallax > 2 mas. No RUWE or ipd cut.
- **FIELD-ISO.** Base cuts, no extract neighbour within 30 arcsec, not a stage-D candidate component, not a U/V component.
- **CHANCE.** Base cuts on the evaluated star, plus all of:
  - exactly one extract neighbour within 30 arcsec;
  - |parallax difference| > 5 combined sigma;
  - |1/plx_1 - 1/plx_2| > 0.25 / plx_1;
  - the evaluated star is not a candidate or U/V component.

  Purity per angle bin: p = (density of the 10-30 arcsec CHANCE bin per unit area) x (bin area) / (bin count), per half,
  reported, never used to cut.
- **Pairs.**
  - **U and V.** As the record defines them; non-velocity columns only.
  - **CAND.** Stage-D pairs after cuts C1-C5 (inventory section 3): 94,491 pairs. No RUWE or ipd cut; missing RUWE kept.
  - Close is 0.3 <= s < 2 kAU, wide is 2 <= s < 30 kAU.
- **Split.** FIT half = 0, VALIDATION half = 1, as crc32(b"DR4RW1:" + decimal source_id) & 1. It is taken on the evaluated
  star's id for FIELD-ISO and CHANCE, and on source_id1 for pairs. Nothing is fitted on the validation half. The
  validation half is evaluated ONCE (`rw1_validate.py`, one run; its output is committed as produced).

## 2. The single-star core (FIT half of FIELD-ISO)

- **Cells.**
  - G: one bin below 6.0, then 0.5 mag bins from 6.0 to 17.0.
  - bp_rp: < 0.8, 0.8-1.2, 1.2-1.8, 1.8-2.5, >= 2.5, and missing.
  - Ecliptic latitude |beta|: 0-30, 30-50, 50-90 deg. This is the scan-coverage stand-in; the number of observations is not
    on disk.
- **Fallback.** A cell with fewer than 300 finite RUWE values uses the cell pooled over |beta|. If that is still below
  300, it uses the G bin pooled over colour and |beta|.
- **Estimator.** Computed on finite RUWE:
  - centre c = half-sample mode (Bickel's recursion: on the sorted values, repeatedly keep the contiguous half,
    ceil(n/2) values, with the smallest range, until <= 3 values remain; c = their mean);
  - width w = (c - median{x : x < c}) / 0.6745;
  - core fraction f_core = min(1, 2 x #{x < c} / n).

  Errors are the SD over 30 bootstrap resamples, with at most 100,000 values per resample.
- **Tail.** T_t = share(x >= t) - f_core x (1 - Phi((t - c) / w)) for t = 1.15, 1.25, 1.4, with binomial errors.
  Reported as "excess tail of isolated field-like stars". It is unresolved companions PLUS anything else that inflates
  RUWE: neighbours fainter than or behind the extract, calibration or attitude noise, chromaticity of red or blue stars, and
  variability. It is not a companion fraction.
- **Isolated shares per cell.** The share at the threshold grid TGRID = (1.0127, 1.0386, 1.10, 1.15, 1.25, 1.4, 2.0,
  3.0); the missing-RUWE share; P(ipd > 0) and P(ipd > 2) among finite RUWE; and 101 quantiles (0.005 to 0.995 and the
  extremes) of finite RUWE for the sampler.
- **Proxy comparison.** The present proxy is read from `cs1_field_250pc_tables.npz`: per 0.5 mag G bin, mu = Q25 + 0.6745
  sig, sig = (Q25 - Q05)/0.9707, from DR4 field stars inside 250 pc with RUWE < 1.4 and ipd <= 2. It is compared with this
  lane's centre and width pooled over colour and |beta| per G bin.
- **Diagnostics.** The same estimator by distance (0-150, 150-250, 250-350, 350-500 pc) and by |beta| bin, per G band.

## 3. The blend response (FIT half of CHANCE)

- **Cells.**
  - Angle to the neighbour (arcsec): 0-1, 1-1.5, 1.5-2, 2-2.5, 2.5-3, 3-4, 4-6, 6-10, 10-20, 20-30.
  - dG = G_neighbour - G_star: < -2, -2 to 0, 0 to 2, 2 to 4, >= 4.
  - Star G: < 13, >= 13.
- **Fallback.** A cell with n < 40 uses the angle bin pooled over dG. If that is still below 40, it uses the angle bin pooled
  over dG and G.
- **Response.** For each quantity X in {RUWE >= t for t in TGRID (finite RUWE only), RUWE missing, ipd > 0, ipd > 2
  (finite RUWE only)}:
  - excess E = (S - Pbar) / (1 - Pbar), where S is the observed share and Pbar is the mean over the cell's stars of the
    isolated probability of their own core cell (section 2);
  - error sigma_E = sqrt((S(1 - S) + 1/n) / n) / (1 - Pbar).

  Reported raw. Clipped to [0, 1] in the model, and made non-increasing in t across TGRID by a running minimum.
- **Second estimate, information only.** The same table from FIT-half CAND components, using the partner's angle and dG.
  Physical pairs carry their own companion statistics; this estimate never enters the model.
- **The function.** blend(theta, dG, G) is the table value of the cell holding (theta, dG, G), constant within an angle
  bin. Below 0 arcsec the first bin applies; at 30 arcsec or more, or with no neighbour, it is zero.

## 4. NSS lists (CAND components inside 250 pc only; section 5 of the inventory)

- **Sets.** Listed = in any astrometric table (`rw1_io.ASTRO_TABLES`); separately, in any table. Matched unlisted: the same
  G bin (0.5 mag) x colour bin x distance bin (50 pc). Each listed star is matched by weighting the unlisted stars of its
  cell (cell weights = listed / unlisted counts).
- **Reported.**
  - RUWE quantiles (5, 25, 50, 75, 95 %), the missing share and the shares >= 1.15 / 1.4 of listed vs matched unlisted
    stars;
  - the listed share among CAND components inside 250 pc with RUWE >= 1.4, with 1.15 <= RUWE < 1.4, and with RUWE <
    1.15.

  Lower bounds, because "unlisted" includes "not queried".

## 5. The model as code (`rw1_model.py`, numpy only) and its calibration files

- **Tables.** `rw1_tables.npz`, committed. Holds the core, isolated shares, quantiles, blend excesses, and errors.
- **Functions.**
  - `ruwe_core(G, colour=None, nobs=None, beta=None)` gives (c, w). nobs is accepted and ignored, because it is not on
    disk. With colour None the colour-pooled value is used; with beta None, the |beta|-pooled value.
  - `ruwe0(Gm, z, colour=None, beta=None)` = c + w z. This is the drop-in for `mod.ruwe0(Gm, z)`.
  - `p_single(G, colour, beta)` gives the isolated probabilities.
  - `sample_single(G, colour, beta, rng, tail=True)`. With tail=True it draws from the isolated quantile function; with
    tail=False, from the Gaussian core. A missing RUWE is drawn at the isolated missing share and returned as NaN.
  - `blend(theta, dG, G)` gives the excesses.
  - `sample_star(G, colour, beta, theta, dG, rng, tail=True, exc=None)`. It works as follows:
    - the core or isolated draw r0;
    - if exc (a companion's var / sig_eff^2, computed by the caller) is given, r0 = sqrt(r0_core^2 + exc), the H4
      convention, with the Gaussian core;
    - a blend draw r_b from F_b(t) = 1 - E_t (piecewise linear in t on TGRID; r_b = 0 where F_b(first) >= u);
    - RUWE = max(r0, r_b);
    - missing with p = 1 - (1 - m_iso)(1 - M);
    - ipd category with P(ipd > 2) = 1 - (1 - i2_iso)(1 - I2) and P(ipd > 0) likewise. ipd is independent of RUWE given
      the cells, and is read 0 when RUWE is missing.

    So P(RUWE >= t) = 1 - (1 - P_iso,t)(1 - E_t) exactly.

## 6. Validation (VALIDATION half, once) and the frozen words

**Model variants.**

| variant | single-star part | blend | companions |
|---|---|---|---|
| M0 | Gaussian core | blend | none |
| M1, THE model | isolated empirical (core + field tail) | blend | none |
| MC, MHI, MLO | Gaussian core + the record's companion excess (populations C, HI, LO) | blend | 4 Monte Carlo draws per star; masses, separations and distances from the pair files |

**V0: field core** (FIELD-ISO validation half). Per G bin (pooled cells), observed P(R < 1.0127) and P(R < 1.0386)
against the core prediction f_core x Phi((t - c)/w). Tolerance: |obs - pred| <= max(0.01, 3 sqrt(sig_obs^2 +
sig_pred^2)). Also the centre and width re-estimated on the validation half: |dc| <= 0.005 and |dw|/w <= 0.15 in >= 90 % of
cells with n >= 1000. PASS if both hold.

**V1: chance sanity** (CHANCE validation half). The excesses by angle bin (pooled dG and G) of the validation half against
the fit half, within 3 combined sigma in >= 80 % of bins. Information only.

**V2: headline.**
- **Group A.** U and V validation halves, close and wide, both stars of each pair.
  - Bins: angle < 2.5, 2.5-4, 4-10, >= 10 arcsec, crossed with star G < 12.5, 12.5-14.5, >= 14.5.
  - Statistics, conditional on the star's own registered cuts (finite RUWE < 1.4; ipd <= 2 for the ipd share):
    P(R < 1.0127), P(R >= 1.15), P(R >= 1.25), P(ipd > 0).
  - Model shares are conditioned the same way: P(R >= t | R < 1.4) = (P_t - P_1.4)/(1 - P_1.4).
- **Group B.** CAND validation half, close and wide.
  - Angle bins: 0-1, 1-1.5, 1.5-2, 2-2.5, 2.5-3, 3-4, 4-6, 6-10, 10-30, >= 30 arcsec.
  - Statistics: missing share, P(R >= 1.4 | finite), P(ipd > 0 | finite), P(ipd > 2 | finite).
- **Tolerance.** In every bin with n >= 100: |obs - pred| <= max(0.01, 3 sqrt(sig_obs^2 + sig_pred^2)).
  - sig_obs is binomial.
  - sig_pred is the star-weighted mean of the table errors of the cells used, which are shared and not divided by n, plus
    the Monte Carlo error for MC/MHI/MLO.

**Expected before running.**
- **Core and blend.** M1 is expected to reproduce the core and the blend part.
- **Small angles.** Below ~2.5 arcsec the CHANCE calibrator is impure (inventory). Its contaminants were selected for
  corrupted parallaxes, so the blend excess there is expected to be biased HIGH: an over-prediction of missing / high-RUWE
  / ipd shares at < 2.5 arcsec is the expected failure mode.
- **Companion tail.** It is expected to be UNDER-predicted by M0 everywhere. M1 carries the field's own tail; if wide-pair
  components have field-like companion statistics, M1 fills it. MC/MHI/MLO are computed as they are.

**Words (each with its numeric lines).**
- **CORE AND BLEND REPRODUCED.** All three hold:
  - V0 PASSES;
  - the core check on pairs PASSES: HSM centre and width of observed finite RUWE (< 1.4) of Group A components at angle
    >= 4 arcsec, per group (U close, U wide, V close, V wide), against the same estimator on M1 draws for the same stars,
    with |dc| <= 0.005 and |dw|/w <= 0.15;
  - the blend check PASSES: Group B missing share, P(ipd > 0) and P(ipd > 2) under M1 within tolerance in every bin with
    n >= 100, close and wide.
- **NOT REPRODUCED (where).** Any of the three fails; every failing bin is listed.
- **TAIL FILLED BY <variants>.** For each of M0, M1, MC, MHI, MLO, the tail checks are:
  - Group A P(R >= 1.15) and P(R >= 1.25) at angle >= 4 arcsec;
  - Group B P(R >= 1.4 | finite) at angle >= 4 arcsec.

  A variant "fills" the tail if it is within tolerance in >= 80 % of those bins with n >= 100. The word names every
  filling variant among MC, MHI, MLO. If none fills it: "TAIL FILLED BY NONE OF THE RECORD'S". M1 (the field-like tail)
  and M0 are reported beside it as "field-like tail: fills / does not fill" and "core + blend only: fills / does not
  fill". The signed mean gap (obs - pred) of each variant over those bins is printed.

## 7. Known answers and twins (`rw1_checks.py`; FIT half and synthetic samples only)

- **KA1.** A synthetic FIELD-ISO sample from `sample_single(tail=True)`, with the real fit-half cells and counts (capped
  at 50,000 per cell), refitted. Passes if |dc| <= 0.002 and |dw|/w <= 0.05 in >= 95 % of cells with n >= 2000.
- **KA2.** The same with a planted core 1.5x wider: a Gaussian with w x 1.5, at fraction f_core, plus the same tail
  draws. Passes if the median recovered ratio is in [1.4, 1.6].
- **KA3.** Neighbour angles shuffled among FIT-half CHANCE stars, then the blend refitted. Passes if, at the pooled
  dG and G level over the 10 angle bins, the missing excess and E_1.4 are consistent with a constant (chi2/dof <= 2), while
  the real fit is not (chi2/dof > 2). If the real fit also has chi2/dof <= 2, it is reported as NO ANGLE DEPENDENCE TO
  REMOVE.
- **TW1.** The core from the UPPER half: w' = (median{x : x > c} - c)/0.6745, f_core' = 2 #{x > c}/n capped at 1, with
  c unchanged. Bites if w' > w in >= 90 % of cells with n >= 1000 AND V0 fails with the upper core.
- **TW2.** dG shuffled within angle bins among FIT-half CHANCE stars. Bites if the dG dependence of the missing excess and
  of P(ipd > 0) at angle < 4 arcsec (pooled G; chi2/dof across the 5 dG bins against their mean) is > 2 for the real fit
  and <= 2 for the shuffled one. If the real fit has none, it is reported as NO dG DEPENDENCE TO LOSE.
- **Velocity-free check and its twin** (section 0): the clean run must pass; the planted run must fail.

## 8. Information lines (no word depends on them)

- **Blend onset.** The angle at which the CHANCE excess of missing, ipd > 0 and RUWE >= 1.4 first falls within 2 sigma
  of zero, reading outward. It is compared with the paper's scales (0.7 / 1.1 arcsec windows, 1.5-2 arcsec BP/RP, 3.6
  arcsec) and stated either way.
- **Shares of RUWE ranges.** The share of U and V stars (all, and validation half) with RUWE >= 1.15 and >= 1.25, and of
  CAND stars with RUWE >= 1.4 or missing. These are the ranges where the paper says error underestimation grows; the paper
  gives no threshold.

## 9. Machine rules

- **Processes.** At most 2, under `caffeinate -i nice -n 17`.
- **Memory.** Resident size measured by `/usr/bin/time -l`, <= 2 GB per process. Before each stage, `memory_pressure`
  must read >= 30 % free.
- **Disk.** Free disk >= 154 GB before each stage. work/ is kept under 1 GB.
- **Stages.** Resumable by output file. SIGTERM stops cleanly.

## 10. Words never used

Confirm, support, rule out, prove, favour (or in favour of), close (of a question). Every change after this file goes in
DEPARTURES.md, committed alone before use, saying which numbers had been seen.
