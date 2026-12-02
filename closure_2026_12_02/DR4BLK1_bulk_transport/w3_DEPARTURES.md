# DR4BLK1 product W3: departures and notes

Product W3 is the cut-13 neighbour cones (step G7) read from ESA's bulk-download repository. Criteria:
`FROZEN_CRITERIA.md` and `ADDENDUM_W3_2026-12-02.md`, neither edited. kappa = 1/2 is FITTED, and footings are never
pooled. Nothing in this lane says what the data show about any theory. Each item states what the criteria or the
registered fetcher say, what W3 does instead, and why. The more conservative reading is taken throughout.

## D0. Memory limit lifted by the owner; speed settings

- **What the addendum says.** W3.3 sets a limit of "Memory under 1.5 GB per job".
- **Owner's words**, verbatim, relayed by the coordinator, 2026-12-02 at about 15:46 UTC: "no memeory limits bro.. this
  is a big deal we need results pushed out as hard and fast as posssible".
- **New ceiling**, set by the coordinator: 12 GB per process and 24 GB for the lane in total.
- **What is unchanged:**
  - what is delivered;
  - the 50 GB transfer cap;
  - 8 concurrent connections at most;
  - checks C1 to C7 and the twins.
- **Before the change.** Every W3 job stayed under 1.5 GB of resident memory except one: the C4/C2/C3 audit peaked at
  1.48 GB, from its whole-column value reads.
- **After the change, measured (synthetic rows, scratch only):**
  - The real run at the registered size is about 49,000 pairs, which comes to about 20 million raw rows and 37 million
    exact rows.
  - At that size, the fetcher's single `run_fetch` assembly peaks at **17.4 GB**. That is still above the 12 GB ceiling,
    so D1 stands under the new ceiling too.
  - W3's chunked assembly runs the same 19.6 million rows in 33 s with a peak of **4.9 GB**, using 5,000 pairs per
    chunk.
- **Speed settings, chosen by the throughput benchmark** (`w3_bench.py`, `w3_pilot.out`): 8 connections, with page
  reads coalesced across gaps of up to 256 KB. The page indexes of every row group are prefetched before the run
  (`w3_prefetch.py`).

## D1. At full size, the assembly runs in chunks of pairs, not in one call of `run_fetch`

- **What the addendum says.** W3.1: the raw rows "are handed to the fetcher's own unmodified code for the plan
  (`plan_pairs`, with its coverage assertion), the exact-cone filter (`assemble_exact`), the completeness check
  (`local_completeness`) and the FITS writer and manifest."
- **What was found.**
  - `run_fetch` holds every raw row in memory at once. It also holds the full exact-cone table, a cKDTree of the raw
    rows, and a Python set of one tuple per exact-cone row (`local_completeness`).
  - At the registered size this was measured at 17.4 GB, over both the original 1.5 GB limit and the new 12 GB
    ceiling.
- **What W3 does.** `w3_cones.run` picks the assembly mode from the number of raw rows. The threshold is 5 million rows.
  - **single** (at or below the threshold). This is the fetcher's own `run_fetch`, end to end, unmodified. Only
    `fetch_units` is replaced by the bulk layer, which is the same substitution the fetcher's offline test makes for
    `launch_query`. The stand-in pilot and the offline test E1 run in this mode.
  - **chunked** (above the threshold).
    - `run_chunked` takes `run_fetch`'s steps in the same order and keeps the same manifest keys.
    - It calls the fetcher's own `assemble_exact`, `local_completeness` and `write_fits` once per chunk of pairs
      (5,000 pairs by default).
    - Each chunk's input is every raw row whose position falls in a level-10 HEALPix pixel that meets one of the
      chunk's cones, widened by 1 arcsec. The rows are read from an on-disk store sorted by that pixel.
    - The chunk files are joined into one FITS file by `concat_fits`.
- **Why the result is the same.**
  - `assemble_exact` keeps the raw row (k, c, s) exactly when source s lies within R_k of cone centre c of pair k, after
    a de-duplication by `source_id`.
  - The de-duplication changes nothing. A repeated `source_id` stops the run through the fetcher's join-multiplicity
    gate, and chunked mode also checks uniqueness across all parts.
  - Each chunk's input holds every raw row inside its cones, located by position rather than by `source_id`. So a
    source whose `source_id` does not encode its sky pixel, but which another pair's range brought in, is still found.
    That is the same set the single call keeps.
  - `local_completeness` counts per pair, so the sum over chunks equals the global count.
- **Tested.**
  - Offline E2: the chunked mode gives the same rows, values and counts as the fetcher's own archive path on a mock
    archive.
  - Offline E2: the streamed FITS file is byte-identical to the fetcher's `write_fits` run on the concatenated chunks.
  - The stand-in pilot (C6) runs both modes on real DR4 rows and compares them.
- **Row order.** Chunked mode keeps the order by pair and by component. Within one (pair, component) group, the order
  of the rows can differ from a single call, because it comes from the cKDTree built on the raw rows. Nothing
  downstream depends on that order (see N1).

## D2. The archive schema probe is replaced by a column audit of every footer

- `fetch_units` sends one `SELECT TOP 5` probe query before any data query. W3 sends no archive query.
- In its place, the C4 column audit runs on the footer of every file of both products, at every start (a resumed
  start included). It checks:
  - each column read exists under the archive's name;
  - its Parquet type equals the `vosi_tables.xml` datatype (long to INT64, double to DOUBLE, float to FLOAT);
  - the file's own VOTable metadata gives the same datatype;
  - the encoding is PLAIN with no dictionary page, the codec is supported, and the page index and `source_id`
    statistics are present.
- Any problem stops the run with the fetcher's own `SchemaMismatch`. No substitute column is used.
- The audit record is written where the probe's record goes (`schema_probe`), labelled as such.
- The fetcher's per-batch gates run unmodified on every part (one part is one astrometry file's joined rows):
  - `check_columns`;
  - the join-multiplicity stop, using the fetcher's `JoinMultiplicity`;
  - the NULL-G count, `n_null_g`.

## D3. Manifest fields that name archive quantities

The keys are the fetcher's, so a reader of the manifest finds the same fields. Their bulk meaning is stated in
`field_notes`:

- `queries_total` is 0, because no archive query is made.
- `received_bytes` holds the bytes transferred from the bulk repository.
- `accepted_bytes` holds the bytes of the per-part FITS files.
- `caps` holds the bulk transfer cap (50 GB). Its `max_queries = 1` is only a placeholder, because `run_fetch`
  refuses a zero.

The manifest also gains:

- `transport` and `transport_departure`, and `spot_check_word`;
- `bulk`: the listing sha256 values; every file read with its listed size, footer sha256, row groups, pages per column
  and the sha256 of the bytes read per row group and column; bytes and GETs; the join counts;
- `local_extract_missing_ids`: every (pair_id, comp, source_id) behind a nonzero `lost`. These are listed only, not
  classified and not repaired. Classifying them under decision 2026-12-02d B1 is the release-day session's job;
- `fetcher_module_sha256_before` and `fetcher_module_sha256_after`.

## N1. Row order (note)

- **The raw rows W3 supplies.** Within each astrometry file, ascending `source_id` (the files are sorted, as C3's full
  reads show). The files come in `source_id` order.
- **The archive's order.** The archive query has no ORDER BY, so its order is unspecified.
- **Where order matters in the output.** `assemble_exact`'s output is ordered by pair, then component, then the
  cKDTree's order for one query point, and that last part depends on the order of the raw rows. So the bytes of the
  neighbours file can differ from an archive-built file even when the rows are identical.
- **Nothing downstream depends on that order.**
  - `cones_cut13.ConeTable` de-duplicates by (pair, comp, source).
  - `cut13_allsource.assemble` builds its catalogue with `np.unique`, so the catalogue is sorted by `source_id`.
  - `cut13._search` uses sorted index sets.
  - Offline test E4 confirms that permuting the neighbour rows leaves `assemble`'s catalogue identical.
- **The test is therefore** identical row sets and values (C7), not identical bytes.

## N2. `rows_raw_unique` in the fetcher's manifest counts columns (a quirk, reproduced, not repaired)

- `assemble_exact` returns `len(T)`, and `T` is a dict of columns. So the fetcher's manifest field `rows_raw_unique`
  holds 10, the number of columns, for the archive run as well.
- W3 writes the value the fetcher's own code gives. In chunked mode it takes the value `assemble_exact` returns.
- The counted number of unique raw rows is in `bulk.raw_rows_unique_counted`.

## N3. Transfer, connections and caches (note)

- **Reads.** Only footers, page indexes and the data pages that hold the planned rows are read, by HTTP byte ranges.
  No file is read whole, so no MD5 check applies. Section 1 of the criteria asks instead for the sha256 of the footer
  and of the bytes read per row group and column, and the manifest carries them.
- **Coalescing.** Page reads within a column chunk are coalesced across gaps of up to 256 KB. Measured on the
  49,000-pair stand-in with 8 connections:

  | gap | data pages | GETs | time |
  |---|---|---|---|
  | 0 | 32.0 GB | 104,146 | about 1.2 h (latency-bound) |
  | 256 KB | 38.2 GB | 39,071 | about 0.5 h |
  | 1 to 16 MB | 42.5 to 43.5 GB | about 29,000 | no faster |
- **Caches.**
  - Footers and page indexes are cached in `real_research/data/widebinaries/dr4_extract_bulk/w3_footer_cache/`. This is
    metadata only, and the folder is git-ignored.
  - The rows read are cached per file in `<out-dir>/q1_<tag>_bulkcache/` (resumable; a cache from another plan is
    refused, using the fetcher's `plan_hash`).
- **Limits.** The default is 8 connections, the maximum. The cap is 50 GB, counted over every session of the run;
  the run stops at the cap and the cache keeps every finished file.
