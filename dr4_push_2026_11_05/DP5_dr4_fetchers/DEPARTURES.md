# DP5 departures from FROZEN_CRITERIA.md (c4c56e708e)

- **D1 (2026-12-02, Gaia DR4 release day, before any NSS id file is fetched or opened).** In the published DR4 data model
  (saved at G1: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/datamodel/vosi_tables.xml`, sha256 60bd5b40...)
  the three A17 diagnostic tables `nss_masses`, `nss_multiplicity` and `optical_pair` have no `solution_type` column, and
  `select_cols` always selected it, so their queries would fail at the archive; `cut12_nss_union.run_a17` then raises for
  a diagnostic table with no file (found by the G1 blind audit, `closure_2026_12_02/DR4G1A_g1_blind_audit/`, finding B1).
  Fix: `select_cols(..., with_type=False)` for the tables the manifest lists in `cut12_nss.no_solution_type_tables`
  (names only, recorded from the data model); the upload transport refuses those tables (its frozen ADQL selects the
  column). No counted table, reading, query text of a counted table or cut is changed. Test `test_dp5_d1_untyped.py`
  4/4 (`.out`); twin `DP5_D1_MUTATE=1` (old behaviour) 2/4, exit 1 (`_MUTATE1.out`); `test_dp5_offline.py` still 6/6.
- **D2 (2026-12-02, DR4 release day, before any NSS id file was written).** The first G5 run (logged in) failed at its
  first table when writing the FITS file: astroquery returns `solution_type` as an object array, which FITS cannot store
  (`KeyError: 'pop from an empty set'`; output kept as `release_2026_12_02/G5_fetch_nss_run1_FITS_OBJECT_DTYPE.out`). D1's
  offline test had planted text as a str array, so it did not catch this. Fix: `write_table` writes object columns as
  fixed-width text (`_fits_safe`); numeric columns unchanged; `cut12_nss_union.load_entries` reads the result
  (checked on empty and filled object columns). No query, table, column or cut changed. `test_dp5_d1_untyped.py` 4/4 and
  `test_dp5_offline.py` 6/6 still pass.
