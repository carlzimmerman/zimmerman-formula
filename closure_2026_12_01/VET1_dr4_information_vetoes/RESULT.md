# VET1 result, 2026-12-02 (code written after the DR4 release, tested on DR3; no DR4 VET1 data fetched or read)

Criteria `FROZEN_CRITERIA.md` (unchanged); pre-data note `NOTE_2026-12-02_RV_PVALUE_COLUMN.md` (unchanged);
implementation readings `DEPARTURES.md`; K2 request `NEEDS_GO.md`. **VET1 has no verdict weight for any theory**; the
headline for form B on DR4 wide binaries stays the 11-05 reading. kappa = 1/2 FITTED; footings never pooled. All DR3
numbers here are code-path tests, NON-SCORING, never results.

## Readiness

**readiness: K1 passed, K3 passed, twin 1 and twin 2 bite, K2 not run.** Section 6 names one word, NOT READY, for a
failed K1-K3 or a twin that does not bite; none of those happened. K2 has not run (its DR3 columns are not on disk and
no query is approved), and V1 has no reading (NEEDS OWNER), so the section 6 checks are incomplete and no VET1 row is
to be printed on DR4 yet.

## Checks (`test_vet1_dr3.out`; twins `test_vet1_dr3_MUTATE1.out`, `test_vet1_dr3_MUTATE2.out`)

- **T0** frozen pipeline sha256 7c884e0e... confirmed before every fit.
- **K1 PASS.** Row P, run through `vet1_rows.py` (the pipeline's own `main()` on the CSV, unchanged), reproduces the
  DR3 pipeline gamma-hat to 1e-9 on both footings, against a fresh run of the pipeline itself and against the stored
  DP3 dry-run log of the byte-identical CSV:
  - local DR3 build `wide_binaries_dr3.csv` (6,210 pairs): canonical 1.0750 (|d| 3.8e-15), alt 1.0775 (|d| 3.8e-15);
    sigma_fit 0.05500 / 0.05125 (printed 0.0550 / 0.0512; compared at the 4-decimal print, 5e-5).
  - DP3 dry-run cones-literal DR3 CSV (6,180 pairs): canonical 1.1375 (|d| 5.1e-15), alt 1.0875 (|d| 4.0e-15);
    sigma_fit 0.05750 / 0.05375.
  The ~0.02 shared-RNG jitter did not touch K1: P is the identical computation, so it reproduces bit for bit up to
  float formatting.
- **K2 NOT RUN.** DR3's `rv_nb_transits`, `rv_renormalised_gof`, `rv_chisq_pvalue` are not on disk (`stage_A.npz` and
  the chunk files hold `radial_velocity` / `radial_velocity_error` only; the El-Badry file holds DR2-era RV columns).
  No query was sent. `NEEDS_GO.md` gives the exact ADQL (`k2_dr3_queries.adql`): `gaiadr3.gaia_source`, 12,420 ids,
  25 queries of <= 500, <= 12,420 rows, ~2.5 MB returned, ~262 kB of ADQL sent; it needs an owner line `GO VET1 DR3`.
- **K3 PASS.** A V1 veto that flags no star gives V1 and V12 subsets byte-identical to the input CSV, fitted
  separately (no cache), with gamma-hat and sigma_fit equal to P exactly on both footings, shift 0. (Run 1 failed only
  K3's byte-identity sub-check, a CRLF/LF line-ending difference; record kept as `test_vet1_dr3_run1_K3_EOL.out`,
  fix described in `DEPARTURES.md` R-j.)
- **Twin 1** (`VET1_MUTATE=1`, `>` on `rv_renormalised_gof` inverted to `<=`): L1's planted vetoed count goes 2 -> 3,
  the run FAILS (exit 1). **Bites.**
- **Twin 2** (`VET1_MUTATE=2`, remove a pair only if both stars are vetoed): L2's planted one-star-vetoed pair is kept,
  the run FAILS (exit 1). **Bites.**
- Logic checks L1-L11 pass (null handling, the two-condition path behind the spec key, the section 5 words and the
  2 sigma_fit line, NOT EVALUABLE below 1,000 pairs without starting a fit, the fetch refusal, the fetch plan, the
  socket guard, the four candidate V1 readings on planted values).
- **S1 (SYNTHETIC planted vetoes, not K2, NON-SCORING)**: every row P / V1 / V2c / V2 / V12 fitted on both footings and
  printed a frozen word; this only exercises the code path.

## V1 determination: NEEDS OWNER (pre-data)

ESA's DR4 product for scan-angle related signals is the table **`gaiadr4.spurious_signal`** (38 columns; documentation
Sections 15.19 and 25.1.2, saved in `docs/`). Its description: "This table contains a variety of statistics and
models which can help in the identification of scan-angle related (spurious) signals." It holds continuous statistics
only; it has no flag column. The documentation's statements that bear on section 2:

- 15.19.1: "We caution that any recommendations provided here are preliminary and might be non-optimal, and we
  encourage the user to analyse the distributions of the various statistics presented here for the specific sample
  under study." The "quick guide" that follows lists fields ("astro_scanangle_sig35 with a relevant lower limit on
  astro_n_obs", etc.) with no numbers.
- 15.19.5.2 (validation): "The selection of astro_scanangle_sig35 > 3.7 yields a fraction of about ∼3% of sources,
  while including the additional condition of astrometric_primary_flag = 'true' from the all_source_astrometry table
  drops the fraction to ∼1%, thus suggesting that applying such cut will minimally cut astrometric constant sources."
  The section calls these "empirical cuts".
- Table 15.11: "Criteria to flag variable sources with primary photometry for which the dominant frequency is
  affected by scan-angle-dependent signals" (Huijse et al. 2026): median G <= 15: `phot_g_scanangle_sig24 > 7.984`,
  or `5.469 < sig24 <= 7.984` and `astro_scanangle_sig35 > 3.715`; median G > 15: `sig24 > 7.206`.
- 25.1.2: for `astro_circ_scanangle_freq_offset`, "An absolute threshold (of e.g. < 1.5·10^-3) can be used to select
  sources for which the periodogram seems unaffected"; for `phot_g_corr_ipd`, "it is recommended to rejected sources
  with an absolute value above a certain threshold" (no value given; 15.19.5.1 cites papers using 0.6-0.8).

Other candidates checked: `gaiadr4.all_source_astrometry.spurious_class` is a categorical code with a documented clean
value 0 ("When this flag is set to 0, the source is not considered a spurious candidate"), but its bits are spurious
SOURCE categories (attitude gaps, processing issues, no AGIS solution, single detection, spike patterns, SSO
matches), not scan-angle signals. `scan_direction_strength_k1..4` / `scan_direction_mean_k1..4` describe the scan
geometry and flag nothing. `gaiadr4.all_source_rvs.scan_angle_signal_*` are RV scan-angle statistics (continuous).
`gaiadr4.gbms.scan_angle_spurious` is a boolean ("Flag set for sources potentially affected by scan angle spurious
signals") but exists only in the performance-verification catalogue of the bottom of the main sequence; its
documentation page was not read.

Section 2's text does not settle which case applies: the product is a set of continuous statistics, ESA calls its
recommendations preliminary, yet it prints numeric cuts. The readings, coded in `vet1_spec_dr4.json` under
`v1.readings` (set `v1.reading` to one name; nothing else changes):

- **R0** NOT EVALUABLE: continuous statistics with no documented recommendation in section 2's sense (the cuts are
  examples and empirical, flagged preliminary); no threshold chosen.
- **R1** `astro_scanangle_sig35 > 3.7` (the validation's astrometric cut); null does not veto.
- **R2** Table 15.11 as printed (scoped by ESA to variable sources with primary photometry; median G from
  `vari_summary.median_mag_g_fov`, null for most stars, so few clauses can fire).
- **R3** `gbms.scan_angle_spurious = true` (boolean, no stated recommendation; GBMS sample only).
- **R4** `all_source_astrometry.spurious_class != 0` (categorical, clean value 0; not scan-angle).

This choice is the owner's. Until it is made, `vet1_fetch.py` fetches no V1 column and `vet1_rows.py` prints V1 and
V12 as NOT RUN.

## V2 determination

Built to the pre-data note: the full three-condition rule (`rv_nb_transits >= 10` and `rv_renormalised_gof > 4` and
`rv_chisq_pvalue <= 0.01`), all three from **`gaiadr4.all_source_rvs`** by `source_id` (spec default; `v2.rule:
two_condition` switches to the section 3 fallback without a code change). Verified in the saved listing:
`all_source_rvs` has all three; `gaia_source` has `rv_nb_transits` and `rv_renormalised_gof` and no `rv_chisq_pvalue`.

Same per-source quantities as DR3's three? Short descriptions agree (DR3 `rv_chisq_pvalue` "P-value for constancy
based on a chi-squared criterion"; DR4 "P-value for radial velocity constancy using a chi-squared criterion";
`rv_nb_transits` and `rv_renormalised_gof` identical). The long DR4 definitions (`docs/dm_all_source_rvs.html`):
`rv_nb_transits` = "The total number of epochs (transits) used to compute radial_velocity_single and
radial_velocity_sys"; `rv_renormalised_gof` = 4.5 nu (RUWE^(2/3) + 2/(9 nu) - 1), nu = rv_nb_transits - 1, provided for
5.5 <= external_apparent_grvs <= 12 and rv_template_teff < 14,500 K.

**Information for the owner (does not change the default):** DR4's `rv_chisq_pvalue` is computed on "the time series
of size N (N = rv_nb_stat_transits_robust) ... for which the large statistical outliers are excluded", i.e. on the
outlier-cleaned epoch series, while the rule's transit count is `rv_nb_transits`. ESA's own suggested DR4 selection is
"rv_chisq_pvalue < 0.01 and rv_renormalised_gof > 4 and rv_nb_stat_transits_robust >= 10" (strict `<` and the robust
count). DR3's long definition was not read in this lane (only GDR4 pages were fetched), so whether DR3's p-value also
excluded outliers is not verified here. In `gaia_source`, `rv_nb_transits` differs in meaning for consolidated
sources: "In the case of a radial_velocity resulting from the modelling of variable or binary stars (i.e.,
radial_velocity_origin other than all_source_rvs), this represents the number of radial velocity epochs utilised in
the fitting algorithm"; its `rv_renormalised_gof` is documented with the same all_source_rvs quantities. Reading all
three from `all_source_rvs`, as the note fixes, avoids that mix.

## DR4 per-star query (not sent; needs `GO VET1`)

With V1 unset, one table: `SELECT t.source_id, t.rv_nb_transits, t.rv_renormalised_gof, t.rv_chisq_pvalue FROM
gaiadr4.all_source_rvs AS t WHERE t.source_id IN (<= 500 ids)`. For a primary catalogue of N_pairs pairs with
N_stars distinct stars (N_stars <= 2 N_pairs): ceil(N_stars / 500) synchronous queries; ~10.6 kB of ADQL each; at most
N_stars rows (only RVS-processed stars have a row); ~200 B per row returned, i.e. <= 0.2 kB x N_stars. Example:
30,000 pairs -> <= 60,000 stars -> 120 queries, <= 60,000 rows, <= ~12 MB returned, ~1.3 MB of ADQL. A V1 reading adds
one table (R1, R3, R4) or two (R2) with the same per-table counts. `vet1_fetch.py --print-queries` prints the plan for
the real catalogue. A duplicate row per source_id stops the fetch for the owner.

## Network use of this lane

Ten GETs of public ESA DR4 documentation HTML pages, 12:17:53-12:18:21Z, all HTTP 200, 1,461,843 bytes in total
(`docs/docs_manifest.json`: URL, UTC, bytes, sha256 per page). No archive / TAP query, no login, no data download.

## Needs the owner

1. The V1 reading (R0-R4 above), pre-data.
2. `GO VET1 DR3` for K2 (`NEEDS_GO.md`), then K2 is run and recorded.
3. `GO VET1` for the DR4 per-star fetch, after G8's primary catalogue exists.
4. Optional, information only: whether ESA's `rv_nb_stat_transits_robust` / strict `<` suggestion matters to him; the
   frozen rule and the note's reading stand unless he says otherwise.

## Files

`vet1_rows.py`, `vet1_fetch.py`, `vet1_docs_fetch.py`, `vet1_spec_dr4.json`, `vet1_spec_dr3.json`, `test_vet1_dr3.py`
and its `.out` files, `k2_dr3_queries.adql`, `NEEDS_GO.md`, `DEPARTURES.md`, `docs/`.

## 2026-12-02 (about 22:25-22:40 UTC): GO VET1 DR3 / GO VET1 run, K2 REFUSED by the archive, nothing fetched

Approval lines used: `GO VET1 DR3` and `GO VET1` (`OWNER_APPROVAL_DR4.md`, commit 19924c1ebb); the `GO VET1 DR3` line
was passed verbatim as `--owner-go-recorded`. Anonymous access only, astroquery's default client name; no login.

- **K2: NOT RUN (archive refused).** The fetch's 25 queries were first checked equal to `k2_dr3_queries.adql` (text
  identical except the file's trailing `;`). Query 1 was refused six times, 22:24:46-22:35Z, each with HTTP 429
  "User (anonymous) has reached the maximum number of jobs allowed per user in the queue (50)" (retry waits 10, 30,
  60, 120, 300 s, then a 600 s wait that was cut off). Stopped by hand at 22:35:19Z after about ten minutes, as the
  run's instructions say. 0 of 25 queries accepted, 0 rows, 0 data bytes. Log: `k2_dr3_fetch_REFUSED_429.out`.
  The anonymous queue limit is per user, and the anonymous user is shared; other lanes on this machine were fetching
  from the archive at the time (likely what filled the queue; not checked). No other route was tried.
- **Readiness word: unchanged, K2 not run.** Section 6 needs K1-K3 before any DR4 VET1 row; K2 has still not run.
- **DR4 fetch: NOT SENT** (step 2 waits for K2). Checked only, no network: `gaiadr4.all_source_rvs` has
  `source_id`, `rv_nb_transits`, `rv_renormalised_gof`, `rv_chisq_pvalue` in the saved listing `vosi_tables.xml`
  (101 columns), so no V2 column is missing. Plan for the registered primary catalogue (`wide_binaries_dr4.csv`,
  sha256 43badf73ec687097..., 7,416 pairs): 14,832 distinct stars, 30 synchronous queries of <= 500 ids, <= 14,832
  rows, ~3.0 MB at 200 B/row. V1 has no reading, so no V1 table would be fetched (DEPARTURES R-f; the GO VET1 line
  says the reading is not chosen by it).
- **Rows P / V1 / V2c / V2 / V12 on DR4: not computed** (no per-star data).
- **V1 still NEEDS OWNER.** The readings were not computed side by side: R1-R4 need V1 tables that R-f fetches only
  after a reading is set, so that the choice stays pre-data.

ADDITION, outside the frozen criteria (post hoc, counts only, no fit): `vet1_addition_splits.py` counts the pairs each
veto removes in DR4HC1's RUWE terciles (pair's larger RUWE, edges 1.0127 / 1.0386, from the local DR4 bulk extract) and
the mass halves (M1 + M2 split at 1.2535). Smoke test only, with an empty per-star file: 7,416 pairs, no NULL RUWE;
cleanest tercile 2,468, top tercile 2,468 (DR4HC1 has 2,472 each with its unrounded edges), mass halves 3,708 / 3,708.
No veto counts exist until the fetch runs.

To resume: re-run the K2 command of `NEEDS_GO.md` (its cache makes it resumable) when the anonymous queue has room,
then the DR4 fetch, rows and `vet1_addition_splits.py`. kappa = 1/2 FITTED; footings never pooled. VET1 has no verdict
weight for any theory.

## 2026-12-02 (22:40-22:56 UTC): K2 run, DR4 rows P / V1 / V2c / V2 / V12 under V1 reading R1, and an addition

Per-star files (outside the repo, `../_external_data/vet1/`), fetched by the release-day session under its own access
with the GO VET1 DR3 / GO VET1 lines (this lane's anonymous attempt above was refused):
- DR3 `vet1_columns_dr3.csv` sha256 af492ebaafa5dd10...: 25 queries, 12,420 of 12,420 stars.
- DR4 `vet1_columns_dr4.csv`, first version sha256 a5f4a8e97a4bb627... (30 queries on `gaiadr4.all_source_rvs`,
  14,831 of 14,832 stars), then rewritten after the spec commit 43de837d9c with `gaiadr4.spurious_signal` added
  (sha256 28b7bce0207b4032...; 30 more queries; 14,832 of 14,832 stars have a spurious_signal row, 10,934 with a
  non-null `astro_scanangle_sig35`, 398 above 3.7). Its four V2 columns are byte-identical to the first version
  (re-serialised sha256 equals a5f4a8e97a4bb627...).
- V1 reading: **R1** (`astro_scanangle_sig35 > 3.7`), owner decision 2026-12-02p (commit 46a48644b4), set in
  `vet1_spec_dr4.json` alone in commit 43de837d9c before the V1 table was fetched.

**K2: PASS (ran, printed its rows; NON-SCORING).** `vet1_k2_dr3.out` / `.json`. P 1.0750 +- 0.0550 / 1.0775 +- 0.0513
(= the K1 values); V2c N 3,365 (2,845 dropped); V2 N 3,170 (195 removed), shift -0.077 / +0.250 sigma_fit(V2c);
V1 / V12 NOT RUN (no DR3 counterpart). With K1 and K3 passed earlier and both twins biting, section 6 is satisfied;
the word NOT READY does not apply.

**DR4 rows** (`vet1_dr4_rows.out` / `.json`; frozen pipeline sha256 7c884e0e... confirmed; `VET1_FIT_GATE=idle`,
no release wrapper alive; footings never pooled):

| Row | N | removed | canonical gamma-hat +- sigma_fit, shift | alt gamma-hat +- sigma_fit, shift |
|---|---|---|---|---|
| P | 7,416 | 0 | 1.1375 +- 0.0475 (reference) | 1.1575 +- 0.0488 (reference) |
| V1 (R1) | 7,029 | 387 | 1.1375 +- 0.0488, +0.000 vs P | 1.1425 +- 0.0463, -0.308 vs P |
| V2c | 7,277 | 139 | 1.1275 +- 0.0475 (control) | 1.1425 +- 0.0450 (control) |
| V2 | 7,060 | 217 (from V2c) | 1.1375 +- 0.0463, +0.211 vs V2c | 1.1625 +- 0.0488, +0.444 vs V2c |
| V12 | 6,828 | 588 | 1.1500 +- 0.0500, +0.263 vs P | 1.1575 +- 0.0500, +0.000 vs P |

Section 5 word for V1, V2 and V12 on both footings: **"No contamination signal from this veto"** (|shift| < 2
sigma_fit). P reproduces the registered headline gamma-hat (1.1375 / 1.1575). The headline stands; VET1 changes no
label. Stars vetoed: V1 398, V2 222; stars V2 can see (rv_nb_transits >= 10): 14,692 of 14,832.

The one star with no `all_source_rvs` row (source_id 1130335581563940480, in the pair on catalogue line 560):
section 3 ("Stars with no RV or fewer than 10 transits are not vetoed (V2 cannot see them)") and DEPARTURES R-d: it is
not V2-vetoed and its pair is not in V2c (it is one of the 139 pairs V2c drops); it stays in P, V1 and V12 unless V1
vetoes it.

### ADDITION, outside the frozen criteria (post hoc; coordinator's request; no word attached)

`vet1_addition_splits.py` -> `vet1_addition_splits_dr4.out` / `.json`. Pairs removed per veto (V2: from V2c; V1 and
V12: from P) in DR4HC1's RUWE thirds (pair's larger RUWE from the local DR4 extract; edges 1.0127 / 1.0386) and the
mass halves (M1 + M2 split at 1.2535):

| Group | N | V2c keeps | V2 removes (of V2c) | V1 removes | V12 removes |
|---|---|---|---|---|---|
| all | 7,416 | 7,277 | 217 (2.98 %) | 387 | 588 |
| cleanest RUWE third | 2,468 | 2,423 | 65 (2.68 %) | 70 | 134 |
| top RUWE third | 2,468 | 2,422 | 87 (3.59 %) | 232 | 306 |
| low-mass half | 3,708 | 3,646 | 52 (1.43 %) | 158 | 208 |
| high-mass half | 3,708 | 3,631 | 165 (4.54 %) | 229 | 380 |

`vet1_addition_rb_gamma.py` -> `vet1_addition_rb_gamma_dr4.out` / `.json`. For each veto, survivors = pairs with
neither star vetoed (pairs the veto cannot see are kept, so V2 survivors are not row V2), removed = the rest. r_b =
DP8's registered ratio (its own bootstrap), weighted mean over the seven bins (weights 1/sig^2); gamma = the frozen
pipeline's --catalog fit on the part. The full sample reproduces the registered seven r_b and gamma; V1 and union
survivors reproduce rows V1 and V12 exactly.

| Part | N | r_b weighted mean | gamma canonical | gamma alt |
|---|---|---|---|---|
| full | 7,416 | +0.0438 +- 0.0092 | 1.1375 +- 0.0475 | 1.1575 +- 0.0487 |
| V2 survivors | 7,197 | +0.0418 +- 0.0092 | 1.1525 +- 0.0475 | 1.1575 +- 0.0462 |
| V2 removed | 219 | +0.0523 +- 0.0573 | fit fails | fit fails |
| V1 survivors | 7,029 | +0.0333 +- 0.0095 | 1.1375 +- 0.0487 | 1.1425 +- 0.0462 |
| V1 removed | 387 | +0.2562 +- 0.0481 | 1.2725 +- 0.3000 | 1.2075 +- 0.3000 |
| union survivors | 6,828 | +0.0353 +- 0.0097 | 1.1500 +- 0.0500 | 1.1575 +- 0.0500 |
| union removed | 588 | +0.2063 +- 0.0340 | 1.2150 +- 0.2862 | 1.2775 +- 0.2687 |

"fit fails": the frozen pipeline's `fit_gamma` raises (no grid point within delta-chi2 1 of the minimum) on 219 pairs.
A sigma_fit of 0.3000 is half the full gamma grid (0.90-1.50): the fit is unconstrained there. Per-bin r_b and bin
counts are in the `.out`. Statistical errors only; the removed parts are small and their bins hold 3-181 pairs.

kappa = 1/2 FITTED; footings never pooled. VET1 has no verdict weight for any theory; no registered label changes.
