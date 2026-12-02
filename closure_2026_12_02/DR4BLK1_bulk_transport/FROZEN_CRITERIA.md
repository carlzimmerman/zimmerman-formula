# DR4BLK1 FROZEN CRITERIA: ESA's bulk-download repository as the transport for the Gaia DR4 fetches

Written 2026-12-02 at about 14:35 UTC, after the DR4 release and before any DR4 data row has been received by this
record. Committed alone, before any code of this lane exists; never edited after commit; any change goes in
`DEPARTURES.md` or a dated addendum. Governing decision:
`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02c_DR4_BULK_TRANSPORT.md` (owner: "Yes, go ahead").
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. What this lane does not touch

No cut, WHERE clause, selection rule, file format, estimator, scorer, label, runbook or wrapper. It changes one thing:
where the rows of a registered query are read from. It runs no curve, builder stage, fit or scorer; the release-day
session does. It computes no physical quantity and prints no verdict.

## 1. Source

`https://cdn.gea.esac.esa.int/Gaia/gdr4/`: the DR4 tables as VOParquet files partitioned by sky region
(`<Product>/data/region=<code>/sector_<n>/<Product>_<code>_<n>_<m>.parquet`), each product with `_MD5SUM.txt` and
`_data_file_sizes.txt`. Anonymous HTTPS, a generic client name, no login, at most 8 concurrent connections. For each
product used the lane records: the two listing files (sha256); every data file touched with its listed size; whether it
was read whole (then its MD5 is checked against `_MD5SUM.txt`) or by byte ranges (then the sha256 of its footer, the
row groups and the columns read); bytes transferred.

## 2. What must be delivered (the equivalence target)

For each registered query, exactly the rows and columns that query would return from the archive table of the same
name, in the file format the frozen step consumes.

- **M1, the Milky Way proper motions (SPM1).** The three row sets SPM1's own queries ask for: the
  `dr3_neighbourhood` rows of the catalogue's 120,309 DR3 identifiers; the `gaia_source` rows of the candidate DR4
  identifiers; the `all_source_astrometry` rows of the candidates that `gaia_source` leaves without a finite five.
  These are fed to SPM1's own selection code (A2.1), table order (A2.2), file writer, counts (A2.6), single-candidate
  variant (A2.7) and check K4 (A2.5), unmodified: the lane replaces the query layer only. Output: `sb1_pm_dr4.csv`,
  `sb1_pm_dr4_single.csv` and SPM1's report, in a folder outside the repository that is not the live archive fetch's.
- **W1, the wide-binary base extract (G3).** The 16 columns of the frozen SELECT for the rows that pass the frozen
  WHERE (`parallax > 3.5 AND parallax_over_error > 5 AND parallax_error < 2 AND phot_g_mean_mag IS NOT NULL AND
  ABS(b) > 10`), evaluated on the bulk columns of those names with SQL semantics (strict inequalities; a NULL in a
  compared column fails the row), in the 12 `source_id` ranges of the printed `G3_queries.adql`, plus the second query
  form of that file (the Sigma_18 map input) if it has one. Written as the chunk files and manifest records that
  `fetch_extract_dr4.py` writes, with the archive's column datatypes, into a separate git-ignored folder
  (`real_research/data/widebinaries/dr4_extract_bulk/`), never into the live `dr4_extract/`.
- **W2 (the multiple-star id files of G5) and W3 (the neighbour cones of G7)** follow the same rules and the same
  checks. Their inputs do not exist yet; their specifics are written as a dated addendum before their code.

## 3. Checks, all required before a bulk-derived file is handed to a scored step

- **B1 reader tests, offline.** On Parquet files written for the test: 19-digit identifiers survive as integers;
  float32 and float64 columns keep their stored type and value; NULLs come back as NULL (never 0, never a fill value);
  rows obtained through row-group selection equal the rows of a full scan.
- **B2 partition map from the files themselves.** Which file holds an identifier is decided from the footers' own
  minimum and maximum `source_id` per file and row group, not from an assumed formula. Every requested identifier
  falls in the range of exactly one file of the product, or is recorded as "in no file's range".
- **B3 selection audit on real files.** For a random sample of at least 20 data files per product (seed recorded),
  the rows obtained through row-group selection equal the rows obtained by scanning the whole identifier column of
  that file.
- **B4 column audit.** Every column read exists in the Parquet schema under the archive's name and with the datatype
  `vosi_tables.xml` gives for it; otherwise the lane stops (no substitute column).
- **B5 WHERE audit (W1).** On at least 20 data files: the count passing each clause and all clauses; rows with a NULL
  in a compared column counted and failing; the latitude clause uses the bulk column `b`.
- **B6 archive spot-check (registered now, run when ESA's queue admits a query).** It uses only queries and approvals
  already on record. M1: the archive result of at least two of SPM1's own batches (1,000 stars) compared field by
  field with the bulk rows for the same stars; if the archive fetch completes, the two `sb1_pm_dr4.csv` files compared
  in full. W1: one archive chunk compared in full with the bulk chunk of the same `source_id` range (same identifier
  set, same values). Equality: integers exact; floats equal after casting both to the archive column's datatype.
- **Twins.** T1: the reader drops the last selected row group; B3 must fail. T2: `>=` in place of `>` in one WHERE
  clause; B5 on a file written for the test must fail.

## 4. Words

- Readiness, per product: **BULK TRANSPORT READY** (B1 to B5 pass for it, twins bite) or **NOT READY: <check>**.
- Spot-check, per product: **SPOT-CHECK PENDING**, **TRANSPORT IDENTICAL**, or **TRANSPORT DIFFERS** (with counts).
  If it differs, the archive rows govern and every result built on the bulk file is re-run on the archive file.
- Beside every result built on a bulk-derived file: "transport: ESA bulk-download repository (departure, owner
  2026-12-02); archive spot-check <word>".

## 5. Limits

Transfer caps as approved: M1 at most 70 GB; W1 at most 150 GB; the lane stops at a cap and reports. Every job stays
under 1.5 GB of memory (the release chain's guard refuses to start beside a larger python job). Free disk is never
taken below 100 GB; only filtered rows are kept; fetches are resumable. No home path, personal name or address in any
file written to the repository; data files stay outside it or in git-ignored folders.
