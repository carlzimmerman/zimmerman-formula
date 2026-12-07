# DR4RVV1 departures (append-only; each entry committed alone before it is used)

Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No epoch-RV value exists
on disk at the time of any entry below unless the entry says otherwise.

## D1 (after the criteria ac219a7d95, before the forecast run; mock numbers only)

Seen: one timing sky each of P-0 and P-DR4 (mock; deleted and redrawn by the forecast with the same seeds): about 3,200
QUIET, 120-330 ACTIVE and 4,000 untested pairs; per-star false-alarm rate about 1.2 %; mock C1 factors 0.99-1.02.
1. RV-ACTIVE holds only about 2-4 % of the pairs, below what the registered fit can use (it needs >= 80 pairs per bin; a
   subset under 200 pairs is not fitted). So the twins T1 and T2 compare QUIET with the UNTESTED set (both large), and
   QUIET with ACTIVE only where ACTIVE has >= 1,000 pairs; the QUIET minus ACTIVE comparison is reported as the difference
   of median vtilde (all pairs, vtilde < 6) and of the anchor-bin median, not as a gamma-hat difference, when ACTIVE has
   fewer than 1,000 pairs. The same rule applies to the data.
2. The range table runs N = 5-120 (N above 120 uses N = 120's line, which flags slightly more; the mocks' transit counts
   stay below 120).

## D2 (before any epoch-RV value exists; after the coordinator relayed facts from the DR4 validation paper, arXiv 2612.02792, PROVISIONAL web read)

Seen: the relayed facts only (source-level rv_invalid_reason and radial_velocity_single_is_valid, 33.9 % valid; RV errors
underestimated by about 1.6 in open clusters; epoch spectra never invalidated, so spurious extreme transits occur; some RVs
corrected for astrometric motion) and 9 forecast skies under the D1 statistic, which were deleted unread (counts only) and
are redrawn under this entry. No epoch-RV value exists on disk.
1. Outlier rule (one spurious transit cannot make a star ACTIVE): when a star has N >= 6 valid transits, the single transit
   with the largest |v_i - vbar_w| / e'_i is dropped before L1-L3. L1 then fails if chi2 (of the N - 1 kept transits about
   their weighted mean) exceeds the 99th percentile of the same dropped-one statistic for N standard normals; L3 fails if
   the kept transits' range exceeds the 99.5th percentile of the dropped-one range; both percentiles tabulated by Monte Carlo
   (200,000 draws per N, N = 6-120, seed 20261205801; N = 5: no drop, section 2 as frozen). L2 is the trend fit on the N - 1
   kept transits, |b| / sigma_b > 4. So a companion seen in one transit only stays hidden; it is never mistaken the other way.
2. Source-level validity (works whatever per-transit fields exist): if the product carries a per-transit validity code,
   section 2's rule stands. If only a source-level flag exists, a star whose source-level RV is flagged invalid is NOT
   EVALUABLE, except when its stated reason is excess scatter or variability (scatter-like), then it is RV-ACTIVE. If
   neither exists, all transits are used. The converter records which case applies, before any value is read.
3. astrometric_motion_corrected (if present): no line uses it; the share of QUIET and ACTIVE stars carrying it is reported.
4. C1 stays the label-blind median calibration on the sample's own stars; the relayed 1.6 is quoted beside the calibrated
   factors as information. The paper's note on neighbour contamination against angular separation: the QUIET / ACTIVE shares
   are reported by angular-separation tercile (information, no line).

## D3 (before any epoch-RV value exists; after verified product facts relayed by the coordinator from the fetch session)

Seen: the relayed facts (archive HTML pages; no epoch value): epoch RVs are a DataLink product, one record per transit,
retrieval types EPOCH_PARAMETERS_RVS_SINGLE (6,910,423,894 records) and EPOCH_PARAMETERS_RVS_DOUBLE (787,312); epoch RVs
exist only for external_apparent_grvs <= 14; by that column 10,535 of 14,832 sample stars and 3,772 of 7,416 pairs are
eligible (`closure_2026_12_03/DR4EA1_epoch_screen/ea1rv_size.*`). The forecast was running (mock only) and none of its
numbers had been read.
1. Double-lined (section 2): a star with ANY record in the DOUBLE product is double-lined; the converter writes those
   source_ids to `double_lined.txt`. Its SINGLE records are still used for the evaluability count but the star FAILS.
2. Eligibility in the scorer is decided by the data (stars with records); the forecast's eligibility proxy (combined RV on
   disk and G_RVS estimated from G and BP-RP below 14: 3,361 pairs) is reported beside the archive's column-based ceiling
   (3,772 pairs). They differ because the archive uses external_apparent_grvs (not on disk here) and does not require a
   combined RV; the forecast's power is scaled to both counts by S(N) = S0 sqrt(N / N0).
3. Disk floor for every run in this lane raised to 157 GB (coordinator).

## D4 (before any epoch-RV value exists; after the forecast commit and one mock test of the scorer)

Seen: the forecast (committed) and the scorer's mock test (work/ only): on QUIET pairs the fit's kappa and the anchor-bin
median under the hypotheses (central case, canonical): P-0 kappa 1.004 +- 0.019, anchor 0.530 +- 0.009; P-DR4 1.040 +-
0.026, 0.554 +- 0.010; P-C 1.062, 0.566; P-LO 1.026, 0.544; P-HI 1.137, 0.615; registered-size boost 0.996 / 0.994,
0.542 / 0.543. The share of P-DR4 skies inside [0.95, 1.05] is 0.62 and its anchor sits 2.7 P-0 sd above P-0's.
Problem: C4 as frozen (kappa in [0.95, 1.05] AND anchors within 2 sd of the P-0 skies) fails most of the time exactly when
companions remain, so it would turn "EXCESS FALLS TO THE COMPANION PREDICTION" into NO WORD and only one outcome could be
read. Change (before use): C4 passes if the QUIET subsample's kappa and anchor-bin median BOTH lie within 2 sd of at least
one frozen prediction for the same pairs (P-0, H_N = P-DR4, or H_B on that footing); if they match none, the estimator's
Newtonian window behaves like no modelled sky and the word is NO WORD. The registration's [0.95, 1.05] kappa window is
printed beside it as the registered pipeline's own flag (not a word-blocker). The anchor level and kappa are also reported
as a secondary discriminator (companions raise both; a boost does not).
Also (no change of a line): the mock test showed C1 reading 1.35-1.38 against an injected 1.30 when companions are present
(companions widen the median chi2 slightly; the label-blind calibration is therefore slightly conservative); C1 now uses the
chi2 of all valid transits (dof N - 1), not the dropped-one chi2, whose median is not that of chi2(N - 2).

## D5 (before any epoch-RV value exists; maps the verified validity coding onto the converter's columns; no threshold changes)

Seen: the fetch session's check of the archive's data-model pages (origin 32ba9122d5; no value read): per-transit
`rv_validity_flag` and `rv_invalid_reason` bits 8 (bright neighbour), 9 (high outlier probability), 10 (scan-angle
signal), 11 (no RV), 12 (per-star rv_std_dev >= 577 km/s), 15 (duplicated transit), 62 (star assumed double-lined); the
source flag `rv_assumed_sb2`; the DOUBLE product. The converter is a transcription of these rules:
1. Rows with bit 15 are DROPPED before anything is counted (they are not transits). Rows with bit 11 carry no RV and are
   dropped too; a star left with no rows is NOT EVALUABLE (its count is 0).
2. `valid` = 1 iff `rv_validity_flag` is true. The flag is authoritative; reason bits do not override it. If the flag is
   true while bits 8, 9, 10, 12 or 62 are set, the transit is used (and counted by bit in the report); if the flag is false
   with no bit set, the transit is unused (counted as "invalid, no reason").
3. `invalid_scatter` = 1 iff `valid` = 0 AND bit 9 is set (an outlier transit: the only per-transit code a companion's
   large velocity swing can produce). CHANGE of the D2 / section 2 wording: transits invalid for a bright neighbour (bit 8),
   scan-angle signal (bit 10) or the gross per-star 577 km/s scatter (bit 12) are NOT scatter-like; they mark blends or
   spurious data, not binaries, so they are simply unused, and a star left with too few valid transits is NOT EVALUABLE,
   never ACTIVE through them. The ">= 50 % invalid_scatter -> ACTIVE" line is unchanged and now reads bit 9.
4. `double_lined.txt` = the union of: any record in `rvs_epoch_parameters_double` (D3); `rv_assumed_sb2` true; any
   transit with bit 62. The three are not assumed equivalent; the converter writes their per-source membership beside the
   list (`double_lined_sources.csv`: source_id, in_double, assumed_sb2, bit62) for the report. A double-lined star FAILS.
5. `source_validity.csv` is NOT written: the product has per-transit flags, so section 2's per-transit rule applies and
   D2's source-level fallback is not used.
No frozen threshold changes (N_MIN 5, span 2.0 yr, 99 % / 99.5 % / 4 sigma lines, C1-C4, words).

## D6 (2026-12-06, before any epoch-RV value is read; after the SINGLE product's file header was seen; transcription only, no threshold changes)

Seen, as relayed by the fetch session (which read the ECSV header only; the coordinating session has opened no epoch
file): the SINGLE product's column names, types, units and descriptions; the row counts of its first two batches (50
of 50 stars with records in each; 1,543 and 1,620 transit rows); every DOUBLE batch so far answered with an empty
body. No data row and no value of any column was printed or read. The header differs from D5's assumptions in four
places, so the converter's mapping is fixed here before it is written.

Columns the converter reads from SINGLE: `source_id`, `transit_id`, `rv_validity_flag` (bool), `rv_invalid_reason`
(int64 bit mask), `rv_assumed_sb2` (bool, per transit), `radial_velocity` (km/s, barycentric frame, used as given),
`radial_velocity_error` (km/s), `obs_time_rv` (d). No other SINGLE column enters any line.

1. **`rv_assumed_sb2` is per transit, not a source flag** (D5 item 4 assumed a source-level flag). A star counts as
   assumed double-lined if ANY of its SINGLE rows has the flag true: the same "any transit" form D5 item 4 already
   uses for bit 62. An empty flag counts as false and is counted. `double_lined_sources.csv` gains two columns,
   `n_sb2_true` and `n_rows`, beside `in_double, assumed_sb2, bit62`. The union rule of D5 item 4 is unchanged.
2. **Time.** `t_yr = obs_time_rv / 365.25`. The scorer uses t only as the span of the valid transits and as
   t - mean(t) (`rvv1_lib.star_test`), so the zero point of `obs_time_rv` does not matter. `obs_time_bary_corr` is NOT
   added: it is at most about 0.006 d against a 2.0 yr line, and leaving it out removes any dependence on a second
   column's unit and sign. Unit guard, run inside the converter: if any star's `obs_time_rv` values span more than
   2,200 d (6.0 yr; DR4 covers 66 months), or the whole sample spans less than 1,000 d, the converter stops and
   writes nothing (the unit is then not days, and the 2.0 yr evaluability line could not be applied).
3. **Rows whose values cannot be used.** After D5 item 1's drop of bit-15 and bit-11 rows:
   - a row with `rv_validity_flag` TRUE whose `radial_velocity`, `radial_velocity_error` or `obs_time_rv` is empty or
     not finite, or whose error is <= 0, is DROPPED and counted ("valid flag, unusable value"), as D5 item 1 drops
     rows that carry no RV. One such row would otherwise make the star's chi2 not a number;
   - a row with `rv_validity_flag` FALSE is KEPT whatever its value columns hold, and empty or non-finite values are
     written as `nan`. The scorer never uses the values of an invalid row; it uses only the count of rows and the
     count with `invalid_scatter`, which D5 item 3 defines from the flag and bit 9 alone. Dropping such rows for a
     missing value would silently switch off the ">= 50 % invalid_scatter -> ACTIVE" line if the archive blanks the
     velocity of invalidated transits. The converter reports how many invalid rows have no finite velocity, by bit.
4. **Duplicates, the DOUBLE product, unused columns.**
   - A (`source_id`, `transit_id`) present more than once (a batch and its retry) is kept once. If two copies differ
     in any column the converter reads, the converter stops and writes nothing.
   - `in_double` = the star's `source_id` appears in a DOUBLE file (D3 item 1), taken from the source_id column of the
     DOUBLE files as the fetch manifest lists them; an empty body is "no record" for that batch. No other DOUBLE
     column is read. The converter reports the number of DOUBLE batches with records and the cross-count of
     `in_double`, `assumed_sb2` and `bit62`. If the whole sample returns no DOUBLE record, that sentence is printed
     at the top of the converter's report and of `--counts`; the union with the two flags still stands, and no line
     changes.
   - Not used, because D1-D5 name none of them: `radial_velocity_status`, `outlier_status`,
     `rv_outlier_probability`, `rv_outlier_condition` (bit 9 carries outliers), `raw_radial_velocity_error`,
     `radial_velocity_mc_error`, `rad_vel_bary_corr`, `obs_time_bary_corr`, `rv_systematic_corr`, and every `vbroad`,
     `grvs`, emission-line and signal-to-noise column. The converter may print value counts of the two status
     columns as information; they enter no line.

Stated limits of this entry: it was written after the header and two row counts were known, and before any value. If
the DOUBLE product's columns, once seen, do not carry `source_id`, or any column named above is missing from a later
batch, a further departure is committed alone before the converter runs on it.

No frozen threshold changes (N_MIN 5, span 2.0 yr, 99 % / 99.5 % / 4 sigma lines, C1-C4, words). The converter is
committed before any value is read, as section 1 requires.

## D7 (2026-12-06, before any epoch-RV value is read; after the converter was committed; three readings D5 and D6 left open)

Seen: the fetch session's report of its converter (`closure_2026_12_03/DR4EA1_epoch_screen/ea1rv_convert.py`, origin
6b9109be36, committed before any value was read), which states three readings in its docstring; and its fetch count
at 08:20 UTC (20 of 211 SINGLE batches, 1,000 of 1,000 stars with records; 21 DOUBLE batches, all empty). No value.
The three readings are taken as this lane's, unchanged:
1. An empty `rv_invalid_reason` is read as 0 (no bit set) and counted. With the validity flag false this is D5 item
   2's "invalid, no reason": the transit is unused.
2. An empty or unreadable `rv_validity_flag` STOPS the converter; it writes nothing. No rule here covers that case, so
   it would need a further departure committed alone before the converter runs again.
3. The star-level flags `assumed_sb2` (D6 item 1) and `bit62` (D5 item 4) are taken over every SINGLE row of the star
   except bit-15 rows (duplicated transits, D5 item 1). A bit-11 row (no RV) therefore still marks its star. The
   converter reports the number of stars whose flag comes only from bit-11 rows.

Note on the empty DOUBLE batches (no line changes): by D3's record counts the DOUBLE product holds 787,312 records
against 6,910,423,894 SINGLE records, about 1 in 8,800. A sample of about 10,535 stars with about 31 transits each
would hold of order 40 DOUBLE records if they were spread evenly, and they are concentrated in a few stars. Empty
batches of 50 stars are therefore the expected answer, and a whole-sample count of zero would not by itself show a
fault of the retrieval. D6 item 4's sentence is still printed if it happens.

No frozen threshold changes.

## D8 (2026-12-06, before any epoch-RV value is read; a second source for the same product; no threshold changes)

Seen, with no data row and no value read by anyone:
- ESA's DataLink data server answered HTTP 503 from 17:44 UTC on 2026-12-06. The fetch stopped at 89 of 211 SINGLE
  batches (4,450 of 10,535 stars) and restarted at 22:53 UTC.
- The coordinating session's listing of folder names in ESA's bulk repository (21:15 to 21:17 UTC, names only).
- The fetch session's report (about 21:20 UTC), from the two size listings and one file footer:
  `Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/` is Parquet with the same 32 columns, in the same order, as the
  DataLink SINGLE files (the integer widths of columns this lane does not read differ); every column D6 uses is
  there; 2,160 files, 319.5 GB, in 1,788 sky regions; the 6,085 stars not yet fetched sit in 304 files, 74.9 GB;
  `RvsEpochParametersDouble/` is about 0.1 GB in all.

The owner's words, coordinating chat, 2026-12-06, verbatim: "try the download again too" (about 20:53 UTC); "try rv
download" (about 21:08); "any other mirror or anywhere that has it?" (about 21:12); and, after he was shown the bulk
route, its size and the higher download cap it needs: "we need RV rigorously bro quit holding me back" (about 22:54).

What changes (the source of the records only):
1. Stars not yet fetched through DataLink may be read from the bulk files of the same two products (SINGLE and
   DOUBLE). Stars already fetched through DataLink stay as fetched. Each star's records come from exactly one source,
   and the fetch session's ledger names the source of every star.
2. Before any bulk-derived record is used, the row-selection check must pass: for stars already fetched through
   DataLink, the list of (source_id, transit_id) in the bulk files equals the DataLink list exactly. Identifiers only
   are compared; no value is compared or printed. If the lists differ for any star, the bulk source is not used until
   a further departure, committed alone, says how the difference is handled.
3. Bulk-derived records are written to batch files with the same columns as the DataLink batches, so the converter
   (origin 6b9109be36) runs unchanged. D5, D6 and D7 apply to every row whatever its source. DOUBLE membership (D6)
   is taken by source_id from the same source as the star's SINGLE records.
4. The result states how many stars and pairs came from each source. A split of the score by source, if printed, is
   information only; the registered statistic is the one over the whole sample.

What does not change: no epoch-RV value is read before the fetch reads DONE; the order converter, `--calibrate`
(calibration.json committed), `--counts`, `--score` once; every threshold, the statistic and the calibration. The
download cap and the transport limits are the fetch lane's own criteria (DR4EA1) and its own departures.

This departure, like D6 and D7, postdates the Zenodo copy of the pre-registration (DOI 10.5281/zenodo.24878866) and is
disclosed with them wherever the result is reported.

No frozen threshold changes.

## D9 (2026-12-06, before any bulk-derived record is used and before any epoch-RV value is read; how D8's item 2 is applied; no threshold changes)

Seen, with no value read by anyone (identifiers and plan metadata only):
- The fetch session's first row-selection check (its record `ea1rv_bulk_check.json`, origin 935019f8c3, committed
  before its bulk run started at 23:04 UTC): four regions (413, 410, 403, 411), 0.90 GB, 310 stars already fetched
  through DataLink. The (source_id, transit_id) lists are identical for all 310: 9,010 rows on each side, none
  differing. The coordinating session read the record's summary fields.
- The fetch session's plan metadata (about 23:08 UTC): the 4,450 stars already fetched are the first 4,450 in
  source_id order; the 6,085 stars read from the bulk files sit elsewhere on the sky; only 49 fetched stars sit in
  the 404 SINGLE files of the bulk run, all in one region, and the run does not read their rows.

What D8's item 2 left open: it says "for stars already fetched through DataLink" and gives no number. The first check
covered 310 of 4,450 (7.0 %), in four neighbouring regions. This departure states that coverage and fixes, before it
runs, a second check that widens it.

1. The first check stands as the pass D8's item 2 asked for before the bulk run. Its coverage, 310 of 4,450 stars in
   four regions, is stated wherever the result is reported.
2. A second identifier-only check runs after the bulk run and before the converter. Its regions are picked from plan
   metadata alone, by this rule: take the regions that hold stars already fetched through DataLink and were not in
   the first check; a region's HEALPix base pixel is the one its fetched stars' source_ids give (the lower one if
   they give two); go round the base pixels that hold such regions in rising order, each time taking that pixel's
   region with the most fetched stars not yet taken (ties: the lower region number); stop before the region that
   would take the check's download past 3.0 GB or the fetch lane's transfer past its cap. The comparison is the first
   check's: for each fetched star in the picked regions, the list of (source_id, transit_id) in the bulk files against
   the DataLink list; no value is compared or printed.
3. If the lists differ for any star in the second check, D8's item 2 applies as written: no bulk-derived record is
   used until a further departure, committed alone, says how the difference is handled. If the cap leaves no room
   for even one region, the second check is not run, that is stated, and 310 stays the coverage.
4. Reported with the result, identifiers only: how many of the stars read from the bulk files have no SINGLE row. For
   comparison, all 4,450 stars fetched through DataLink had SINGLE records. If more than 1 % of the bulk-source stars
   (61 of 6,085) have none, a row-selection fault is suspected and no bulk-derived record is used until a further
   departure, committed alone, says how it is handled.

What does not change: everything D8 left unchanged. No epoch-RV value is read before the fetch reads DONE; the order
converter, `--calibrate` (calibration.json committed), `--counts`, `--score` once; every threshold, the statistic and
the calibration. The download cap and the transport limits are the fetch lane's own criteria (DR4EA1).

This departure, like D6, D7 and D8, postdates the Zenodo copy of the pre-registration (DOI 10.5281/zenodo.24878866)
and is disclosed with them wherever the result is reported.

No frozen threshold changes.

## D10 (2026-12-07, after `--counts`, before any pair velocity of a quiet subset is read; the score is not run; no threshold changes)

Seen, with no pair velocity read by anyone (`--counts` reads epoch RVs and non-velocity columns only):
- The fetch read DONE at 01:13:36 UTC. Sources: DataLink 4,450 stars, bulk files 6,085 (the fetch session's
  `ea1rv_star_source.csv`, origin a77f537608). Row-selection checks, identifiers only: 310 of 310 stars identical
  (origin 935019f8c3) and, under D9, 632 of 632 in eight regions (origin 34551eeda8); together 942 of the 4,450
  DataLink-fetched stars (21.2 %), none differing. D9 item 4: 0 of 6,085 bulk-source stars without a SINGLE row.
- The converter's report (origin 813e7fccb3): 397,175 transits kept, 304,931 valid, 91,243 invalid for scatter
  (validity bit 9).
- `calibration.json` (origin 3d86dc2ad4): f between 0.90 and 1.29 for G_RVS 4 to 13, and 4.54 for G_RVS 13 to 14
  (844 stars).
- `counts.out` (origin c0d8a9eb59): QUIET 1,735 pairs, ACTIVE 2,979, not evaluable 2,702. C2: the fail rate among
  clean stars is 0.291 (n 3,259) against the 0.25 line, FAILS. C3: PASSES (z 2.04, 155 stars). Power: S = 1.06
  canonical, 1.40 alt.

The lane's word, by section 6, at the counts stage: **NO WORD on both footings (C2 fails).** S is under 2 on both
footings as well, so NO POWER would have applied had the controls passed. This is the registered outcome and is
reported as such.

What changes (procedure only; decided by the coordinating session):
1. `--score` is not run. Section 6 fixes the word without it, and the score would add only the pair-velocity read on a
   quiet list that C2 says is driven by noise. gamma-hat on an RV-quiet subset stays unread by everyone.
2. A revised veto, if one is written, is a separate registration (DR4RVV2), committed alone before any pair velocity of
   a quiet subset is read, and it lists everything above as seen. Its design may use epoch RVs, validity bits,
   magnitudes and the controls, never a pair velocity. This lane's criteria, thresholds, statistic and scorer are not
   edited.
3. If no revised veto is registered, or it reads NO WORD or NO POWER at its own counts stage, this lane's `--score` may
   still be run once for the record, under a further departure committed alone first.

This departure, like D6 to D9, postdates the Zenodo copy of the pre-registration (DOI 10.5281/zenodo.24878866) and is
disclosed with them wherever the result is reported.

No frozen threshold changes.
