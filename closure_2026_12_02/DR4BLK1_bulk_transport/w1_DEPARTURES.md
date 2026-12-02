# DR4BLK1 product W1: departures from FROZEN_CRITERIA.md

Product W1 is the G3 wide-binary base extract read from ESA's bulk-download repository. kappa = 1/2 is FITTED, and
footings are never pooled. Nothing in this lane says what the data show about any theory. Each item below states what
the frozen criteria say, what was found, and what was done instead.

## D1. `ipd_frac_multi_peak` is int32 in the bulk files and short in the archive table (check B4 fails as frozen)

- **What the criteria say.** B4 (section 3) requires every column read to exist "in the Parquet schema under the
  archive's name and with the datatype `vosi_tables.xml` gives for it; otherwise the lane stops (no substitute
  column)."
- **What was found** (2026-12-02, from footers only, before any data column chunk was read):
  - `GaiaSource_0010_001_001.parquet` (285,979 rows, one row group): the Parquet type of `ipd_frac_multi_peak` is
    `int32`. The file's embedded VOTable metadata (`IVOA.VOTable-Parquet.content`, version 1.0) declares
    `<FIELD name="ipd_frac_multi_peak" datatype="int" ucd="stat.value">`. The footer statistics give min 0, max 98 and
    0 NULLs.
  - `vosi_tables.xml` (gaiadr4.gaia_source) gives `short`. The archive's FITS output for a short column is TFORM `I`
    (int16), which is what the DR3 archive chunks written by the same fetcher carry.
  - The other 17 columns agree in name and datatype. `w1_b4.out` holds the full table for a second file.
  - **So W1's readiness word as frozen is NOT READY: B4.**
- **Decision.** The lead decided to continue, after the freeze, on the lane's report: "proceed as your option (a),
  under a recorded departure, and keep the frozen word honest." The frozen word stays NOT READY. Because of that, no
  step of the chain may read W1's folder without the owner's word.
- **What is done instead.** The column is read under its own name, with no substitute, and cast from int32 to int16
  so that the chunk file carries the archive's datatype (FITS `I`). The cast is made only after these proofs, and any
  failure is a hard stop, never a clip:
  1. Per file, before its rows are used: the footer min and max of the column in every row group lie in
     [-32768, 32767] (`process_file`, "D1 STOP" on failure).
  2. On the rows actually kept: every value is checked again before the cast.
  3. NULLs.
     - The archive encodes a NULL short in its FITS output with a TNULL keyword.
     - The DR3 chunks have no TNULL for this column, and the audit (ST-gs) says the column is never NULL.
     - The archive's exact TNULL value for a short is not established here. So a NULL in a kept row is a hard stop
       ("encoding not established"), not a guess.
     - NULLs are counted per file from the footer (`d1_footer_nulls`) and on kept rows (`kept_nulls`).
  4. The offline test feeds a value of 40000. The run refuses it: `w1_tests.out`, "D1 refuses ... (no clipping)".
- The totals of these proofs over all files are in `manifest_dr4_bulk.json` under `bulk.d1_*` and in `w1_RESULT.md`.

## N1. The query-text file carries a log line (note, not a departure from the criteria)

- `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/G3_queries.adql` was rewritten on release day. The file is
  untracked, with mtime 2026-12-02 09:35 local time, and its sha256 when read was `aca2be02b7d2...5efc2b`.
- Its first line is `DP9: Gaia archive login OK`, which is the login hook's output, captured with the printed queries.
- `w1_extract.load_spec` reads only the lines that begin with `SELECT ` and refuses any other line that contains query
  text. It checks:
  - that there are 12 chunk queries and 1 Sigma_18 query;
  - that each range equals level-0 pixel k (`k * 2^35 * 4^12`);
  - that the WHERE text, the Sigma_18 WHERE and the SELECT text equal the clauses the code implements.
- The file was only read, never edited.

## N2. Transfer saving by two phases (note, not a departure)

- Phase 1 reads `source_id` and the five compared columns of every row group.
- Phase 2 reads the other 11 SELECT columns only for a row group in which at least one row passes the W1 WHERE.
- A row group that phase 2 skips contributes no W1 row whatever those columns hold, so the delivered rows are
  unchanged.
- B3 (20 files) checks the result against an independent read of all 18 columns in one piece.

## N3. Things the bulk path cannot reproduce byte for byte (note)

- **Row order.** The archive query has no ORDER BY, and the DR3 archive chunks are not in source_id order. W1 writes
  ascending source_id, with ties kept stable. Stage E/F/G seeded draws depend on row order (message to the lead,
  2026-12-02). Identical row sets and values are the test (B6), not identical bytes.
- **FITS header cards.** EXTNAME is `votable`, as in the archive's files. The TTYPE, TFORM, TUNIT, TUCD and TCOMM cards
  are built from `vosi_tables.xml` (TCOMM cut to 68 characters). STIL's DATE-HDU, STILVERS and STILCLAS cards and
  TUTYP are not written. So the sha256 of a W1 chunk can never equal the sha256 of an archive chunk.
- **Sigma_18.**
  - The archive returns GROUP BY rows in no fixed order. W1 writes ascending hpx7, as float64 (TFORM `D`, as the
    archive returned for `GAIA_HEALPIX_INDEX` on DR3), with `n` as int64 (`K`).
  - Only pixels with a nonzero count are written, as GROUP BY does.
  - hpx7 = source_id >> 45, which is the documented level-12 index (source_id // 2^35) divided by 4^5.
  - The builder fills its map by pixel index (`sigma18_map`), so the order of these rows does not matter downstream.
- **Manifest.**
  - The records have the shape that `fetch_extract_dr4.py` writes. `transport` reads "bulk-download byte ranges", and
    the added fields are `transport_source`, `bulk`, `departures` and `row_order`.
  - `seconds` per chunk is null, because a chunk is assembled from many files, not fetched by one job.
  - Each chunk record also carries `repeated_source_id_rows`.
- **Section 1 records.**
  - No data file was read whole, so no MD5 check applies.
  - For each file, its done-record (`dr4_extract_bulk/parts/*.done.json`) holds the listed size, the sha256 of the
    footer, and the sha256 of every column chunk read in every row group.
  - The two listing files are saved in `dr4_extract_bulk/listing/` and their sha256 is in the manifest.
