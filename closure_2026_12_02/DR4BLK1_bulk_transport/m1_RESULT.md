# DR4BLK1 M1 result: SPM1's Milky Way proper-motion rows through ESA's bulk-download repository

Run 2026-12-02, 14:35 to 15:41 UTC (final attempt 15:03:55 to 15:40:29 UTC, 2,194 s). Criteria `FROZEN_CRITERIA.md`
(not edited); departures `DEPARTURES.md` (D1 to D10). kappa = 1/2 FITTED; footings never pooled; not theory closed.
Nothing here computes a velocity, curve or score, and nothing here says what the data show about any theory.

transport: ESA bulk-download repository (departure, owner 2026-12-02); archive spot-check TRANSPORT IDENTICAL

## Readiness word

**BULK TRANSPORT READY** (M1). B1, B2, B3 and B4 pass; twin T1 bites (B1 and B3); the page-reader audit added under D2
passes and its twin bites. B5 and T2 belong to W1 (D8).

## Checks

- **B1, offline reader tests** (`m1_tests.out`): 17 of 17 pass (19-digit ids exact; float32 and float64 keep type and
  value; NULL stays NULL in arrow, astropy (masked) and SPM1's own row dictionaries (None); row-group selection = full
  scan on a sorted, a shuffled and a statistics-free file; two-stage read = one-stage read; SPM1's unmodified code end to
  end on a toy catalogue through the stand-in query layer; SPM1 script unchanged; URLs outside the repository refused).
  Twin T1 (`m1_tests_MUTATE1.out`): 14 of 17, the three selection checks FAIL, as required.
- **B4, column audit** (`m1_map.out`): every column read exists in every one of the 7,418 data files' schemas under the
  archive's name with the `vosi_tables.xml` datatype (long -> int64, double -> float64, float -> float32): PASS for
  `dr3_neighbourhood` (4 columns, 1,788 files), `gaia_source` (9 columns, 2,813 files), `all_source_astrometry`
  (8 columns, 2,817 files).
- **B2, partition map from the footers** (`m1_map.out`, `m1_run.out`): every row group of every file carries min / max
  statistics. `source_id` ranges never overlap. For `gaia_source` all 140,536 candidate ids fall in exactly one file's
  range; for `all_source_astrometry` 4,900 of 4,901 do and 1 falls in no file's range (recorded). For the cross-match key
  `dr3_source_id` the ranges overlap widely; each of the 120,309 DR3 ids falls in 1 to 177 files' ranges, none in no
  range. "Exactly one file" does not hold there; the conservative reading (D1) read the `dr3_source_id` column of all
  1,714 files whose range holds any id, so no matching row can be missed.
- **B3, selection audit on real files** (`m1_b3_audit.out`, seed 20261202): 20 of 20 files equal per product, two
  target sets per file (60 files, 120 comparisons): PASS. Twin T1 (`m1_b3_audit_MUTATE1.out`): 0 of 20 per product:
  FAIL, as required.
- **Page reader audit (D2)** (`m1_pages_audit.out`, seed 20261203): 12 of 12 `gaia_source` and 12 of 12
  `all_source_astrometry` files bitwise equal to pyarrow's whole-chunk decoding, NULLs included: PASS. Twin
  (`m1_pages_audit_MUTATE1.out`): 0 of 6: FAIL, as required. No page in the run fell back to a whole chunk.
- **SPM1 file integrity**: `spm1_fetch_pm.py` sha256 eb15b4f6...117ee2b (= committed blob 7639937c) before and after.

## How the rows were located (and why complete)

Cross-match: stage 1 read the whole `dr3_source_id` column of every file whose footer range could hold a catalogue id
(1,714 of 1,788; the other 74 cannot, min / max being exact bounds) and kept every row whose `dr3_source_id` is one of
the 120,309 ids; stage 2 read `source_id`, `angular_distance`, `magnitude_difference` of the files with a hit. 140,536
rows for 120,297 stars. GaiaSource: every one of the 140,536 candidate DR4 ids (a superset of what SPM1 asks) located
in its one file by `source_id` range; stage 1 the whole `source_id` column of those row groups; stage 2 the data pages
holding the found rows (offset index). All 140,536 found, no duplicate; 4,901 with NULL five. All-source: those 4,901;
4,579 found, 3,774 of them with NULL five. The stand-in `astroquery.gaia` answered SPM1's own 484 queries (241
cross-match, 241 curated, 2 all-source) with exactly the rows whose key is in each query's IN list.

## SPM1's report (`spm1_dr4_report.out`, unmodified code)

- cross-match: 140,536 rows for 120,297 of 120,309 stars (241 queries)
- proper motions: curated 120,297 of 120,297 (241 queries); all-source asked 804, got 804 (2 queries)
- A2.6 counts: stars 120,309; written 120,293; no_counterpart 12; one 106,161; several 14,136; dr4_id_differs 1,947;
  from_gaia_source 119,493; from_all_source 800; dropped: no_counterpart 12, pm_null 4
- K4 median |DR4 - DR3| pmra 0.03354, pmdec 0.03513 mas/yr (< 0.1 each) -> PASS; SPM1 exit 0
- files: `sb1_pm_dr4.csv` sha256 171a0fca8a5b30cd3361d71af7a842eef3d127cc2bbacadf8d2fe5db9b169935 (120,293 rows);
  `sb1_pm_dr4_single.csv` sha256 49bb0fcf21627bba90b11b2b933086b8ee098b822473364fbeb2de8007aa9d99

## B6, archive spot-check (`m1_spotcheck.out`)

The live archive fetch had completed by the end of this run. All 484 archive batches (241 cross-match, 241 curated, 2
all-source) have a bulk batch of the same query; 261,637 rows each side; 0 differing batches; 0 unmatched rows
(integers exact, floats after casting to the archive datatype). Full CSV comparison: 120,293 rows each, 0 only on one
side, 0 differing, the two files byte-identical (same sha256 for both CSVs). Word: **TRANSPORT IDENTICAL**.

## Transfer and limits

Lane total recorded 53.87 GB against the 70 GB cap (data reads 47.38 GB; map 0.74; B3 and twin 1.35; page audits 0.79;
reader-build probes about 3.6), plus at most about 0.5 GB of a stopped first attempt (D5, D6). Final attempt 27.27 GB in
94,230 GETs. Free disk 305 GB. Memory: the 1.5 GB per-job limit was exceeded by the map step (1.84 GB) and by the main
process during SPM1's own phase (1.98 GB resident, 0.58 GB footprint) (D4).

## Files

Lane folder: `m1_reader.py`, `m1_pages.py`, `m1_query.py`, `m1_map.py`, `m1_run.py`, `m1_tests.py`, `m1_b3_audit.py`,
`m1_pages_audit.py`, `m1_spotcheck.py`, `m1_manifest.py`; outputs `m1_tests.out`, `m1_tests_MUTATE1.out`, `m1_map.out`,
`m1_b3_audit.out`, `m1_b3_audit_MUTATE1.out`, `m1_pages_audit.out`, `m1_pages_audit_MUTATE1.out`, `m1_run.out`,
`m1_spotcheck.out`, `spm1_dr4_report.out`, `spm1_dr4_report.json`, `m1_transport_manifest.json` (home paths removed),
`DEPARTURES.md`, this file. Outside the repository, `_external_data/sb1_dr4_bulk/`: the two CSVs, SPM1's report, the
manifest, the maps, listings (with sha256 in the manifest), footer and row caches, the bulk row tables
(`m1_bulk_*.parquet`), console logs.
