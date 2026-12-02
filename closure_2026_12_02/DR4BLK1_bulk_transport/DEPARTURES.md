# DR4BLK1 departures and readings (product M1)

Written 2026-12-02 by the M1 run, beside `FROZEN_CRITERIA.md` (never edited). None changes a table, column, WHERE
clause, selection rule (A2.1, A2.2), file format, cut, estimator, scorer or label. kappa = 1/2 FITTED; footings never
pooled; not theory closed. Nothing here says the data favour the framework.

- **D1, B2 key for the cross-match.** B2 speaks of the footers' minimum and maximum `source_id`. SPM1's cross-match
  query selects `dr3_neighbourhood` rows by `dr3_source_id`, so M1 locates those rows by the footers' own
  `dr3_source_id` statistics (and records `source_id` statistics too). The files are ordered by DR4 `source_id`
  (no row-group range overlaps its neighbour); their `dr3_source_id` ranges are wide and overlap (1,621 of 1,788 row
  groups overlap the next; a range is a median 17 times the file's `source_id` range). So "every requested identifier
  in the range of exactly one file" does NOT hold for the cross-match key: the 120,309 DR3 ids fall in the ranges of 1
  to 177 files each (histogram in `m1_run.out`), none in no file's range. Conservative reading taken: the whole
  `dr3_source_id` column of every file whose range holds any requested id was read (1,714 of 1,788 files; the other 74
  cannot hold one, since min / max are exact bounds of the column), and the other three columns of every file where a
  requested id was actually found. For `gaia_source` and `all_source_astrometry` (key `source_id`) every requested id
  fell in exactly one file's range.
- **D2, two-stage reads (transport detail, not in the criteria).** Stage 1 reads the identifier column of each chosen
  row group whole and finds the wanted rows; stage 2 reads the other columns only for row groups with a wanted row. For
  `gaia_source` and `all_source_astrometry`, stage 2 fetches only the data pages holding the wanted rows, located with
  the files' own Parquet offset index and decoded by `m1_pages.py` (PLAIN values, definition levels, ZSTD), because whole
  column chunks would have taken the lane past its 70 GB cap (estimate 46.3 GB for `gaia_source` alone after 20 GB of
  cross-match). The page reader is checked against pyarrow's own whole-chunk decoding on 24 real files
  (`m1_pages_audit.out`, PASS, 62 rows x 7-8 columns each, NULLs included, bitwise equal) and its twin (page lookup
  shifted by one row) fails on all 6 files tried (`m1_pages_audit_MUTATE1.out`). Any page the decoder does not handle
  falls back to the whole chunk and is recorded in the manifest's `mode`.
- **D3, superset fetch.** `gaia_source` rows were read for every cross-match candidate (140,536 DR4 ids), not only for
  the chosen counterparts SPM1 asks for; `all_source_astrometry` rows for every candidate without a finite five in
  `gaia_source`. The stand-in query layer returns, for each of SPM1's own queries, exactly the rows whose key is in that
  query's IN list (the archive's semantics), so the superset changes no row SPM1 receives.
- **D4, memory.** The map step (`m1_map.py`, 8 threads parsing 7,418 footers) reached a peak resident size of about
  1.84 GB for a short time, over the 1.5 GB job limit; the first run attempt (8 threads) reached 1.40 GB resident and
  was stopped by hand before the GaiaSource phase. Cause: the allocator kept freed download buffers. The run was
  rebuilt to read each file in a recycled single-threaded worker process (each about 150-200 MB). The main process held
  about 0.6 GB in the cross-match phase and about 1.2-1.3 GB in the GaiaSource phase (it parses the 1,624 footers to
  plan the reads; 1.32 GB in the all-source phase, peak 1.42 GB at the end of the bulk phase). **The limit was
  exceeded once more:** `/usr/bin/time` gives the main process a maximum resident size of 1.98 GB over the whole
  attempt, reached after the bulk phase, while SPM1's own code ran on the bulk rows (SPM1 loads the catalogue and
  builds its astropy tables and row dictionaries; macOS "peak memory footprint" 0.58 GB, so most of the resident size
  was allocator-retained pages). Stated plainly: two jobs of this lane (the map step and the final SPM1 phase) went
  over 1.5 GB resident for a time. Workers stayed at 150-230 MB each.
- **D5, attempts.** Attempt 1 (threads, stopped by hand at about 250 cross-match files, about 2.5 GB transferred);
  attempt 2 (worker processes) finished the cross-match (cached) and stopped at the concatenation of empty cached
  batches (a schema mismatch on files with no wanted row; fixed: empty batches are skipped); attempt 3 resumed from the
  cache. Cached batches were not fetched again. Rows are identical whichever attempt fetched them (same code path, same
  byte ranges, cache keyed by file, ids, columns and row groups).
- **D6, transfer accounting.** The 70 GB cap is counted over the whole lane step, including the map, the B3 audits and
  twin, the page audits and twin, throughput / memory probes made while building the reader (about 3.6 GB in total,
  not logged to a file) and the stopped attempt. The third attempt ran with its own cap set to 43 GB, the part of the
  70 GB left at its start by this tally; it used 27.27 GB. Lane total recorded: 53.87 GB (data reads 47.38 GB:
  cross-match 20.11, gaia_source 22.83, all_source_astrometry 4.44; map 0.74; B3 and twin 1.35; page audits and twin
  0.79; probes about 3.6), plus at most about 0.5 GB of the stopped attempt 1 not kept in its cache. Totals are in
  `m1_RESULT.md` and `m1_transport_manifest.json`.
- **D10, B6 source.** By the time the bulk run finished, the live archive fetch had completed (its CSV is dated about
  15:26 UTC, before the bulk CSV at 15:40 UTC). The spot-check therefore compared all 484 archive batches and the full
  CSV files, read only, as the criteria allow ("if the archive fetch completes, the two files compared in full").
- **D7, B3 target ids.** B3 used, per sampled file, ids drawn from the file's own identifier column, the catalogue's
  DR3 ids in the file's range, and 10 absent ids (set A), and ids from one random row group plus the absent ids (set B).
  For `gaia_source` and `all_source_astrometry` the catalogue's DR3 ids stand in for the DR4 candidate ids (same sky).
- **D8, not applicable to M1.** B5 and twin T2 belong to W1 (the WHERE audit); M1 sends no WHERE clause.
- **D9, SPM1's approval text.** SPM1 refuses DR4 queries without `--owner-go-recorded` and a `GO SPM1` line in the
  approvals file. Its GO SPM1 line (2026-12-01) and the GO BULK line (2026-12-02) are both on record; the run passed
  the text "GO SPM1 2026-12-01 and GO BULK 2026-12-02: transport ESA bulk-download repository (DR4BLK1 M1)". SPM1's
  report does not print that text.
