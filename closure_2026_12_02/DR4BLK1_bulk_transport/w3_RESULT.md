# DR4BLK1 product W3: neighbour cones of cut 13 from ESA's bulk files: readiness before the run

Written 2026-12-02. The criteria are `FROZEN_CRITERIA.md` and `ADDENDUM_W3_2026-12-02.md`, neither edited. The
departures are in `w3_DEPARTURES.md`. kappa = 1/2 is FITTED, and footings are never pooled. This lane is transport only:
it flags no third star, applies no cut, computes no statistic and gives no verdict on any science question.

## Word

**READY TO RUN: C1 to C4 and C6 pass, and the twins bite. C5 and C7 follow the run.**

The addendum's word **BULK TRANSPORT READY** needs C5 as well. C5 consists of the fetcher's own gates on the real
candidate list, so it can only be given after the run:

- the plan's coverage assertion;
- the exact-cone row count;
- `lost`, with its identifiers listed.

The archive spot-check word is **SPOT-CHECK PENDING**.

Every result built on this file must carry the line: "transport: ESA bulk-download repository (departure, owner
2026-12-02); archive spot-check SPOT-CHECK PENDING".

## The run command (start it when the candidate list exists)

```
python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_cones.py --stage-a real_research/data/widebinaries/dr4_extract/stage_A.npz --pairs-csv dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/candidates_dr4.csv --spec-json dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/spec_dr4.json --tag dr4_all --out-dir real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk --manifest closure_2026_12_02/DR4BLK1_bulk_transport/w3_manifest_q1_dr4_all.json
```

- **Defaults:** 8 connections, coalescing gap 256 KB, 50 GB cap (counted over all sessions), 5,000 pairs per chunk, and
  the assembly mode picked automatically (above 5 million raw rows it is chunked).
- **`--spec-json`:** the same override file the release script passes to the archive fetch. It holds `{}` today.
- **Resuming:** the run is resumable. Rerun the same command and finished files are not read again.
- **Before reading any data page**, it prints the exact projected bytes and GETs, and stops if they would pass the cap.
  If it stops there, rerun with `--gap-kb 0` (the model gives 32.0 GB instead of 38.2 GB).
- **Output:**
  - `real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk/q1_dr4_all_neighbours.fits`, in the fetcher's format;
  - the manifest named above.
- **For G8,** pass it as `--neighbours <that file> --neighbour-pairs <candidates_dr4.csv>`.

## Checks

| check | outcome | numbers | output |
|---|---|---|---|
| C1 reader and join, offline | PASS | 12/12 | `w3_tests.out` |
| twin T1, drop the last selected row group | BITES | R2 and E1 fail offline; C3 fails on 20/20 real files per product | `w3_tests_MUTATE1.out`, `w3_audit_MUTATE1.out` |
| twin T3, inner join | BITES | J1 and E1 fail | `w3_tests_MUTATE3.out` |
| C4 column audit, every footer of both products | PASS | 0 problems | `w3_audit.out` |
| C2 partition map from the footers | PASS | astrometry 2,817 files, 6,180 row groups; photometry 3,409 files, 7,550 row groups; 2,793,009,568 rows each; no overlapping spans | `w3_audit.out` |
| C3 selection audit, 20 files per product (seed 20261202) | PASS | 651,021 / 457,470 id rows identical; values and NULLs identical on 5 files each | `w3_audit.out` |
| C5 the fetcher's gates | follows the run | the coverage assertion runs before any transfer; `lost` and its ids go into the manifest | manifest |
| C6 stand-in pilot (100 DR3 pairs, real DR4 files) | PASS | `assemble_exact` and `write_fits` accept the arrays; single and chunked modes agree | `w3_pilot.out` |
| C7 archive spot-check | SPOT-CHECK PENDING | tool tested offline (IDENTICAL on a clean mock, DIFFERS on a planted difference) | `w3_spotcheck.py` |

### C1, offline (`w3_tests.out`, 12/12 pass)

- **Reader.** 19-digit identifiers come back exact as int64. float64 and float32 values are bit-identical, including
  1e-38, 3.4e38 and -0.0. A NULL comes back as NULL, never 0, and becomes NaN after the archive form, while a real 0.0
  stays 0.0.
- **Selection.** Row-group and page selection equal a full scan on 75 random range sets, with data pages v1 and v2 and
  ZSTD and SNAPPY compression.
- **Join (J1).**
  - A row with no photometry row and a row whose photometry G is NULL both come back with a NULL G.
  - 5 astrometry rows go in and 5 come out.
  - A duplicated photometry row multiplies the join, as SQL does, and the fetcher's join-multiplicity gate stops the
    run.
- **End to end on a mock repository (E1).** W3 gives the same neighbours file as the fetcher's own archive path,
  answering its own SQL text over the same tables. Rows and values are identical bitwise, with NULL G and NULL
  parallaxes included. The comparison covered 12,253 mock sources, 838 NULL-G photometry rows and 16,928 exact rows.
- **Chunked mode (E2).** It equals the archive path too, and its streamed FITS file is byte-identical to the fetcher's
  `write_fits` run on the concatenated chunks.
- **Completeness (E3).** A planted local-extract source was removed. `lost` equals the archive path's count, `usable` is
  false, and W3 lists the identifiers.
- **Spot-check tool (E5).** On the mock, the C7 tool gives TRANSPORT IDENTICAL and, on a planted difference, TRANSPORT
  DIFFERS.
- **Fetcher modules (E4).** They are unchanged: the sha256 equals the committed blob and the release script's
  registered hash, before and after.

### C2, C3 and C4 on the real files (`w3_audit.out`)

- **C4.** Every column read exists in every file under the archive's name, with the `vosi_tables.xml` datatype (long to
  INT64, double to DOUBLE, float to FLOAT). The file's own VOTable metadata agrees. There is no dictionary page, the
  encoding is PLAIN, the codec is ZSTD, and the page index is present. No column was stored as a wider integer, so W1's
  departure D1 has no counterpart here.
- **C2.**
  - The footers' statistics cover every row group: none is missing statistics, and there are 0 NULL `source_id` values.
  - No two row-group or file spans overlap.
  - My thrift parse of every footer agrees with pyarrow's.
  - Both products hold 2,793,009,568 rows, which is the documented all_source row count.
- **C3.** The selection was compared with a full read of the identifier column, using pyarrow's own decoder on the
  whole column chunks.

  | product | files | id rows identical | value check |
  |---|---|---|---|
  | astrometry | 20/20 | 651,021 | all 8 columns, on 374,272 rows (5 files) |
  | photometry | 20/20 | 457,470 | G, on 85,525 rows (5 files) |

### C6, the stand-in pilot (`w3_pilot.out`): **stand-in, not a result; rows discarded**

The pilot took 100 DR3 final-catalogue pairs as stand-in positions and ran the whole path on the real DR4 bulk files.

- **Path.** 93 astrometry files and 93 photometry files were read: 50,702 raw rows, 58,692 exact rows.
- **Join.** No raw row lacked a photometry row. 1,551 raw rows have a NULL G.
- **Single and chunked modes** give the same rows and bytes per row.
- **Completeness.** The fetcher's count is 23 of 739. These are DR3 identifiers checked against DR4 rows, so a nonzero
  number is expected and is not classified.
- **Tuned rerun** (8 connections, 256 KB gap):
  - 119.3 MB in 1,235 GETs, 39 s;
  - per pair: 1.19 MB, 12.3 GETs, 0.39 s;
  - peak resident memory 1.09 GB.
- **Discarded.** All rows, caches and manifests were deleted afterwards.

## Extrapolation to 49,000 candidates (the registered estimate)

- **Linear upper bound.** The pilot alone extrapolates linearly to 58.5 GB and 5.3 h. That is an upper bound, because
  the pilot's isolated pairs share no pages, and it is the wrong model.
- **Model from metadata.** The model uses the footers and page indexes of the real files, with no data pages read. It
  computes exactly the pages and GETs the reader would read for 49,000 stand-in pairs drawn from the DR3 stage-F pairs:
  - **38.2 GB in 39,071 GETs at the default 256 KB gap** (astrometry 32.6 GB, photometry 5.6 GB);
  - 32.0 GB in 104,146 GETs at gap 0.
  - A check run of 20 pairs read exactly the projected bytes and GETs (21,247,438 bytes, 46 GETs).
- **Measured throughput** (`w3_bench.py`, 8 connections, real spans of this plan):

  | GET size | rate | full data pages |
  |---|---|---|
  | about 1 MB (256 KB gap) | 22.6 MB/s and 21 GET/s | about 0.5 h |
  | 300 KB (gap 0) | 7.2 MB/s and 23.5 GET/s | about 1.2 h |
  | 1 to 16 MB gaps | about 26 MB/s | no faster, 4 to 5 GB more |

  - 8 processes gave the same rate as 8 threads (26.1 MB/s).
  - Decoding runs at 295 MB/s per core, so it is not the bound.
- **What bounds the run.** The binding constraint is the rate per connection at these GET sizes, about 3 MB/s per
  connection. More connections would speed the run up roughly in proportion; that is an estimate, not measured above
  8. The connection count was not raised.
- **Expected wall time.**
  - About 0.5 h for the data pages. All page indexes are already cached: 13,730 row groups, prefetched.
  - Plus about 1 to 3 min for the plan, the footers and the join.
  - Plus about 1 min for the chunked assembly, measured at full synthetic size: 19.6 million raw rows and 37 million
    exact rows in 33 s, with a peak of 4.9 GB.
- **Caveats.**
  - DR3 stage-F positions stand in for the DR4 candidates. The real list may differ in number, sky spread and
    parallaxes, and the cone radius is 30 x parallax arcsec.
  - The server is shared with sibling lanes, so throughput varies: one benchmark class ran at 12.7 MB/s.
  - The projection gate stops the run before any data page if the cap would be passed.

## Delivery: how rows are located, and why that is complete

- **Ranges.** The planned ranges are the fetcher's own `plan_pairs` ranges (level-12 pixels times 2^35 in source_id),
  after its own coverage assertion.
- **Row groups.** For each product, every file and row group whose footer statistics (min and max `source_id`) meet a
  range is selected. C2 shows the statistics are present everywhere and the spans are disjoint, so a row in a range
  lies in exactly one selected row group, or in none.
- **Pages.** In those row groups, the identifier pages whose page-index min and max meet a range are read. Rows are kept
  when `source_id` lies in [lo, hi). A NULL `source_id` never matches. For every other column, the pages holding the
  same rows are read.
- **Proof against a full read.** Offline R2 and real-file C3 show that row-group plus page selection equals a full read.
- **The join.** Photometry rows are read for the same ranges. A photometry row matching an astrometry `source_id` lies
  in the same range, so the join is complete. The join is LEFT OUTER on `source_id`: every astrometry row is kept, with a
  NULL G when there is no photometry row or its G is NULL.
- **The archive form.** The joined rows are written as FITS with the archive's datatypes and NULL masks, and read back
  through the fetcher's own `table_arrays`, as `fetch_units` does with the archive's answers.

## NULL G and duplicates

- **NULL G.** A NULL G stays NULL (NaN). It is counted as `rows_without_g_raw` and `rows_without_g_exact`, as the
  fetcher counts it.
- **Duplicate entries of the same star.** Audit B2's duplicates have different source_ids, so they are delivered as the
  archive would deliver them, with nothing removed.
- **A repeated `source_id`.** Whether it comes from the table itself or from a multiplied join, it stops the run through
  the fetcher's `JoinMultiplicity` gate, as on the archive. Nothing is repaired.

## Row order

- **The question.** Does the output depend on the order of the raw rows? Yes, but only for row order within each
  (pair, component) group. `assemble_exact` orders by pair, then component, then the cKDTree's order, which depends on
  the order of the raw rows.
- **The order W3 supplies.** Ascending `source_id` within each file, files in `source_id` order. In chunked mode the
  rows come from a store sorted by position pixel. The archive's order is unspecified.
- **Nothing downstream depends on it.**
  - `ConeTable` de-duplicates by (pair, comp, source).
  - `cut13_allsource.assemble` sorts by `source_id`, and `cut13._search` uses sorted sets.
  - Offline E4 confirms that permuting the rows leaves the catalogue identical.
- **So the comparison is** of row sets and values (C7), not file bytes.

## Deviations

These are in `w3_DEPARTURES.md`:

- **D0.** The memory limit was lifted by the owner, at 15:46 UTC. The new ceiling is 12 GB per process.
- **D1.** At full size the assembly runs in chunks of pairs. The fetcher's single `run_fetch` would take 17.4 GB at the
  registered size, measured. The fetcher's own `assemble_exact`, `local_completeness` and `write_fits` are called per
  chunk, and equivalence is proven and tested.
- **D2.** The column audit of every footer replaces the archive's schema probe.
- **D3.** Manifest fields that name archive quantities are kept with their bulk meaning stated.

Notes:

- **N1.** Row order.
- **N2.** The fetcher's `rows_raw_unique` holds the number of columns (10), not rows. W3 reproduces this quirk and does
  not repair it.
- **N3.** Transfer and caches.

## Transfer today (tests, audits, pilot, model, benchmark, prefetch)

About 3.2 GB in total, under the 5 GB limit set for today:

| step | MB |
|---|---|
| audit | 1,386 |
| twin audit | 304 |
| pilot, twice | 240 |
| model | 26 |
| benchmark | 1,116 |
| page-index prefetch | 57 |
| projection check | 21 |

Only anonymous HTTPS range GETs were made, to cdn.gea.esac.esa.int under /Gaia/gdr4/All-source/. No TAP or ADQL query
was made and no credential was used.

## Files

- **Code:** `w3_reader.py`, `w3_cones.py`, `w3_tests.py`, `w3_audit.py`, `w3_pilot.py`, `w3_bench.py`,
  `w3_prefetch.py`, `w3_spotcheck.py`.
- **Outputs:** `w3_tests.out`, `w3_tests_MUTATE1.out`, `w3_tests_MUTATE3.out`, `w3_audit.out`,
  `w3_audit_MUTATE1.out`, `w3_pilot.out`.
- **Notes:** `w3_DEPARTURES.md`, this file.
- **Caches** (git-ignored, metadata only):
  `real_research/data/widebinaries/dr4_extract_bulk/w3_footer_cache/` holds the listings, 6,226 footers and the page
  indexes of 13,730 row groups.

## C7 when the archive fetch has data

```
python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_spotcheck.py --stage-a real_research/data/widebinaries/dr4_extract/stage_A.npz --pairs-csv dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/candidates_dr4.csv --tag dr4_all
python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w3_spotcheck.py --full --tag dr4_all
```

- **First command (partial archive fetch).** It compares the raw rows of every completed archive unit with W3's raw rows
  in the same ranges, once those units cover at least 1,000 pairs. Before then it prints SPOT-CHECK PENDING.
- **Second command (completed archive fetch).** It compares the two neighbour files in full.
- **Both are read-only.** They read the archive fetch's folder `real_research/data/widebinaries/dr4_extract/dp3_q1/` and
  make no network access.
