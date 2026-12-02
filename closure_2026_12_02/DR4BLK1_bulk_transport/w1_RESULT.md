# DR4BLK1 product W1 (G3 base extract from ESA's bulk files): result

## Readiness word for W1, as frozen: **NOT READY: B4** (ipd_frac_multi_peak is int32 in the bulk files, short in the archive's table list)

**Diagnostic, stated beside the word.**
- It is the same column under the same name, stored in a wider integer type: Parquet `int32`, with the VOParquet
  metadata `datatype="int"`.
- It is cast to the archive's `short` (FITS `I`) only after these proofs:
  - footer min/max inside int16 in every row group of all 2,813 files (overall min 0, max 100);
  - footer NULLs: 0;
  - NULLs in kept rows: 0;
  - every kept value re-checked before the cast.
- The other 17 columns pass B4. B1, B2, B3 and B5 pass, and both twins bite.
- The decision to continue was the lead's, taken after the freeze (departure D1, `w1_DEPARTURES.md`).
- **Because the frozen word is NOT READY, no step of the chain may read this folder without the owner's word.**

**Archive spot-check (B6): TRANSPORT IDENTICAL** for the three ranges that the archive fetch had completed (chunks 00,
01 and 02). No other range was compared yet. Details below.

Sentence to carry: "transport: ESA bulk-download repository (departure, owner 2026-12-02); archive spot-check TRANSPORT
IDENTICAL (chunks 00-02; chunks 03-11 PENDING)".

kappa = 1/2 is FITTED, and footings are never pooled. This lane builds no pair, computes no statistic and says
nothing about any theory.

## Checks

| check | outcome |
|---|---|
| B1 reader tests, offline (`w1_tests.out`) | 19/19 PASS: 19-digit ids exact; float32/float64 kept; NULLs stay NULL (NaN in the FITS float columns, never 0); row-group reads equal a full scan; SQL WHERE on rows placed on every boundary and with a NULL in each compared column; Sigma_18 GROUP BY; chunk edges; FITS round trip; B4 and D1 refusals |
| T1 (W1_MUTATE=1, last row group dropped) | offline 12/19 (`w1_tests_MUTATE1.out`); on 2 real files, B3 FAILED as designed. BITES |
| T2 (W1_MUTATE=2, `>=` for `>` in parallax) | 16/19; the plx = 3.5 row passes and B5-offline fails (`w1_tests_MUTATE2.out`). BITES |
| B4 column audit (`w1_b4.out`, and again per file inside the run) | 17/18 PASS; **ipd_frac_multi_peak FAIL as frozen** (D1); `b` and `parallax_over_error` read as stored, never recomputed |
| B2 partition map | 20 sample files: footer source_id spans disjoint; all 2,813 files: 0 overlapping spans; 0 rows outside the 12 ranges |
| B3 selection audit (`w1_b3_b5_audit.out`, seed 20261202, 20 files) | 20/20 PASS against an independent fsspec + pyarrow read of all 18 columns in one piece, filtered by a pyarrow expression (every value, row count, Sigma_18 counts) |
| B5 WHERE audit (20 files) | 12,375,295 rows scanned; 25,074 pass W1; 760,962 NULL parallax/parallax_over_error/parallax_error rows, all failing; 0 stored NaN; G and b never NULL |
| completeness | done-records for 2,813 of 2,813 listed files; rows scanned 2,000,033,276 = sum of footer row counts = vosi table size 2,000,033,276 |

Full-run clause counts (all files):

| clause | count |
|---|---|
| parallax > 3.5 | 45,070,181 |
| parallax_over_error > 5 | 257,385,481 |
| parallax_error < 2 | 1,739,992,472 |
| G not NULL | 2,000,033,276 |
| \|b\| > 10 | 604,808,133 |
| all five (W1) | **5,013,512** |
| Sigma_18 WHERE | 34,452,951 |

- NULLs in compared columns: parallax, parallax_over_error and parallax_error are each NULL in 147,284,662 rows. This
  is the same number as the audit's ST-gs parallax NULL count.
- Stored NaN in compared columns: 0.

## Pilot and full run

- **Pilot** (`w1_pilot.out`): 3 files of 51.7, 238.1 and 320.4 MB, read one at a time.
  - Transfer: 114.2 MB in 4.8 s.
  - Extrapolation: **108.6 GB**, against the 150 GB cap. The worst case, with phase 2 on every row group, is
    0.246 x 580.7 = 143 GB.
  - Extrapolated wall time: 0.16 to 0.32 h, assuming the rate scales with the number of streams.
- **Full run**: 4 workers, 28.6 min wall.
  - Transfer: 86.87 GB in the run, plus 1.00 GB for the listing, footer, audit and twin reads, so **87.87 GB in
    total**.
  - Phase 2 was needed in 2,168 of 6,100 row groups.
  - Peak resident memory: 1,312 MB in the run and 1,268 MB in assembly, both under 1.5 GB. A guard was set at 1.35 GB.
  - Free disk afterwards: 308 GiB.
- **Pilot against outcome.** The pilot overestimated the transfer by 25 %: more row groups than in the pilot sample
  lie wholly at |b| < 10 or hold no W1 row. The pilot also underestimated the time, because the run was not 8 streams
  and the rate did not scale linearly.

## Rows per chunk (W1 output)

| chunk | rows |
|---|---|
| 00 | 348,035 |
| 01 | 418,044 |
| 02 | 397,938 |
| 03 | 386,154 |
| 04 | 404,198 |
| 05 | 333,348 |
| 06 | 376,896 |
| 07 | 484,090 |
| 08 | 469,782 |
| 09 | 355,689 |
| 10 | 473,754 |
| 11 | 565,584 |
| **total** | **5,013,512** |

- No source_id repeats within any chunk.
- `sigma18_hpx7.fits` has 196,608 pixels (every level-7 pixel is non-empty) and counts 34,452,951 sources.

## B6 archive spot-check (`w1_spotcheck.out`, `w1_spotcheck.json`)

- The archive fetch's chunks 00, 01 and 02 (read only, in `real_research/data/widebinaries/dr4_extract/`) were
  counted complete because their sha256 matches the archive fetch's own manifest
  (`prep_2026/gaia_dr4_prep/catalog_builder/manifest_dr4.json`, read only, `transport` async).
- Each was compared in full with the bulk chunk of the same range:

| chunk | archive rows | bulk rows | ids in one side only | value differences in all 16 columns |
|---|---|---|---|---|
| 00 | 348,035 | 348,035 | 0 / 0 | 0 |
| 01 | 418,044 | 418,044 | 0 / 0 | 0 |
| 02 | 397,938 | 397,938 | 0 / 0 | 0 |

- Column names, order and FITS formats are equal on both sides, and neither side carries a TNULL card.
- **TRANSPORT IDENTICAL** for these ranges.
- Chunks 03 to 11 are pending. When the archive fetch writes them, rerun with
  `python3 -B closure_2026_12_02/DR4BLK1_bulk_transport/w1_spotcheck.py --archive-manifest prep_2026/gaia_dr4_prep/catalog_builder/manifest_dr4.json`.

## Format decisions and evidence

- **Columns and datatypes.**
  - The columns are the 16 of the printed SELECT, in that order. They are read from `G3_queries.adql` and checked
    against the implemented clauses.
  - The FITS formats are `K D D D E D D E E E E E E I E E`. These are the DR3 archive chunk's formats minus
    `non_single_star`, and they are what `vosi_tables.xml` gives for DR4.
  - The archive's own DR4 chunks 00 to 02 carry the identical formats.
  - EXTNAME is `votable`, as in the archive's files.
- **NULLs.**
  - A NULL float is NaN, as in the archive's FITS output (the DR3 chunks hold NaN for NULL bp_rp and RV, and the DR4
    archive chunks match value for value, including NaN).
  - Integer columns had no NULL in any kept row (source_id and ipd_frac_multi_peak). The run would have stopped on
    one, because the archive's TNULL choice is not established.
  - NULLs kept in the output: 43 in pmra_pmdec_corr, 745,099 in bp_rp, 797,180 in ruwe, and 3,409,411 each in
    radial_velocity and radial_velocity_error.
- **Row order.**
  - W1 writes ascending source_id. The registered fetcher writes the archive's unordered output: no ORDER BY, no sort
    (`fetch_extract_dr4.py` lines 147-167). The DR4 archive chunks 00 to 02 have 46,818, 53,786 and 50,619 descents.
  - Stage A (`build_catalog.py` lines 86-99) keeps file order and the first row of any repeated id.
  - Seeded draws in stages E and G depend on row order (pair_search blocks line 187; line 572; vt_error_mc), so they
    vary with order as Monte Carlo noise. The release-day session was told this.
  - The equivalence test is therefore the row set and its values, not the bytes.
- **Sigma_18.**
  - hpx7 = source_id >> 45 (`GAIA_HEALPIX_INDEX(7, ...)`), written as float64 (`D`, as the archive returned on DR3);
    n is int64 (`K`).
  - Rows are in ascending hpx7, and only nonzero pixels are written.
  - The builder fills its map by pixel index, so the order does not matter there.
- **Manifest** (`dr4_extract_bulk/manifest_dr4_bulk.json`; the copy without data is `w1_manifest_dr4_bulk.json`).
  - It has the shape of the records `fetch_extract_dr4.py` writes: table, columns, where, sigma18_where, spec_json,
    transport, owner_go, tool, chunks{query, rows, sha256, seconds, fetched_utc}, sigma18, total_rows.
  - Added fields: `transport_source`, `bulk`, `departures` and `row_order`.

## Deviations

- **D1**: the ipd_frac_multi_peak datatype; the frozen word stays NOT READY: B4.
- **N1**: the query-text file now carries a login log line, which is skipped.
- **N2**: the two-phase read.
- **N3**: what cannot be byte-identical (row order, STIL header cards, the absence of a whole-file MD5 check).

All four are in `w1_DEPARTURES.md`.

## Files

Lane folder (`closure_2026_12_02/DR4BLK1_bulk_transport/`):
- code: `w1_reader.py`, `w1_extract.py`, `w1_tests.py`, `w1_spotcheck.py`;
- check outputs: `w1_tests.out`, `w1_tests_MUTATE1.out`, `w1_tests_MUTATE2.out`, `w1_b4.out`, `w1_pilot.out`,
  `w1_b3_b5_audit.out`, `w1_assemble.out`, `w1_spotcheck.out`, `w1_spotcheck.json`;
- records: `w1_manifest_dr4_bulk.json`, `w1_DEPARTURES.md`, `w1_RESULT.md`.

Data (git-ignored, `real_research/data/widebinaries/dr4_extract_bulk/`):
- `chunk_00.fits` to `chunk_11.fits`, `sigma18_hpx7.fits`, `manifest_dr4_bulk.json`;
- `listing/` (the two listing files);
- `parts/` (2,813 filtered-row npz files and done-records);
- `w1_other_bytes.json` and the run, audit and assembly logs.

sha256 of the outputs:

```
87b28744d0627958de0cda1a5a6f6aba5c5de49df7e1e1929b1628d5d1c50e98  chunk_00.fits
d773231fc53495cc6cad0357d57191aa77278c83b36d8a9b8712db5d83500ddd  chunk_01.fits
ffcd8ef6a56daf727860661d1657159f448f0f8023f043d29bde6f7729f425f0  chunk_02.fits
841923f47659a8e0ab15b36e06a8018126d6293e5eabccae94deea370940ff7d  chunk_03.fits
c3386976ffdb3ea85c594d4a3779335c5ead0ac03376de11a8488027b4870a63  chunk_04.fits
9c5ce3da3ed1f8e5832d909ba53206ec3a889655de9d1eb1e571f54b302a3d9a  chunk_05.fits
9b362185ace23cbd49eb4ce426ba30bd91fd7ec82ed0f0fa68daa4c0e8679bde  chunk_06.fits
1eea096c4c63c4c4042dda8b76d3ee67d05e97292dda6767736563006c53b587  chunk_07.fits
6a15cc96ddf014df2ac74a92f348e7612955f13df346d72f30f7668176273b1d  chunk_08.fits
a219afd991c83110d3835b55096ce6170ef6970ee33333721a6c4d166316131f  chunk_09.fits
28e0fc1861dde0f69f3beb89a5fc9caa6d7ef94d1a63dc9cc7329ee05996758c  chunk_10.fits
b74c07c3a7f24cf36dd9431848d71e1501b082ee353c00bb4f3b7e25c5ba5fb4  chunk_11.fits
28588a481b11cb356a5cefe7e1af3712f967e82d64d8847ce87b379d4a5088f7  sigma18_hpx7.fits
056e80545ba39c6939dc0d5dbd3a23c24d15eec9a7a362f2dfea180f4a6a1b98  manifest_dr4_bulk.json
```

The sha256 of the listing files: `_data_file_sizes.txt` da6b16e5a968...ddd86 and `_MD5SUM.txt` e11269a14d9a...26011.
