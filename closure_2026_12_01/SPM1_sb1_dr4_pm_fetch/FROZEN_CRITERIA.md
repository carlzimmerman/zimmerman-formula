# SPM1 frozen criteria: the fetch that builds SB1's Gaia DR4 proper-motion file

Written 2026-12-01, the day before Gaia DR4 (ESA: archive opens 2026-12-02 12:00 CET). No Gaia DR4 byte exists. Committed
alone, before any script or number. Owner's words in chat, 2026-12-01: "Yes, write it" (to: "Should I write the Milky Way
proper-motion fetch script tonight and test it on DR3, so it's ready at 6 AM?").
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. Why

SB1 AMENDMENT_A2.md (deposited in DR4OC1 v1.1, DOI 10.5281/zenodo.24640777) fixes how SB1 takes DR4 proper motions
(A2.1 counterpart, A2.2 table order, A2.3 file layout, A2.5 check K4, A2.6 counts, A2.7 variant, A2.9 transport) and names
the run `sb1_curve_a2.py --catalog OU.fits --run dr4 --pm FILE`. No code builds FILE. SPM1 writes that code. It implements
A2 as filed and adds no rule: where A2 is silent, the choice is transport and is stated here before the data.

## 1. What the script does (`spm1_fetch_pm.py`)

1. Reads the 120,309 DR3 identifiers `GAIAEDR3_SOURCE_ID_x` of Ou+24's file as exact 64-bit integers (A2.10), and the
   file's DR3 proper motions for K4 only.
2. **Counterparts (A2.1).** Queries the cross-match table (default `gaiadr4.dr3_neighbourhood`, columns `dr3_source_id`,
   `source_id`, `angular_distance`, `magnitude_difference` per the draft data model of 2026-06-26) for every identifier.
   Only these four columns are selected; no flag or ranking column (the draft lists `probable_match` and
   `proper_motion_propagation`) is selected or read. Every row is a candidate; the smallest angular distance wins; an
   exact tie goes to the smallest absolute magnitude difference; a star still tied is dropped; a star with no row is
   dropped. If the table gives no distance column, the distance is computed between the two catalogue positions as
   published (Ou's `RA`/`DEC` against DR4 `ra`/`dec`, no epoch propagation); if it gives no magnitude difference, the
   difference of `GAIAEDR3_PHOT_G_MEAN_MAG` and DR4 `phot_g_mean_mag`. If DR4 has no such table, the spec sets it to
   null, the exact identifier is used, and every output line says so.
3. **Proper motions (A2.2).** For every chosen counterpart, the five quantities `pmra, pmdec, pmra_error, pmdec_error,
   pmra_pmdec_corr` from the curated table (default `gaiadr4.gaia_source`); a counterpart absent there, or with any of
   the five null, from the all-source table (default `gaiadr4.all_source_astrometry`), the five taken together; null
   there too, the star is dropped.
4. **The file (A2.3).** `sb1_pm_dr4.csv`: `source_id` (DR3 id), the five quantities, `dr4_source_id`, `n_candidates`,
   `ang_dist`, `mag_diff`, `pm_table`. `sb1_pm_dr4_single.csv`: the same rows with `n_candidates == 1` (A2.7 variant).
5. **K4 (A2.5).** Median |DR4 - DR3| of pmra and pmdec over matched stars, each < 0.1 mas/yr. A FAIL prints "K4 FAIL:
   check the transport" and exits 3; the file is still written; the rule of step 2 is never changed by K4.
6. **Counts (A2.6).** No counterpart / one / several; DR4 id differs from DR3 id; rows from each table; dropped, by
   reason. Per bin from 15 kpc outward, using Ou's `RGC` column and the DR3 gate's bin edges (`sb1_dr3.json`); stated as
   such (SB1's DR4 bins are built by `sb1_curve_a2.py` and may differ). No threshold: no count can void SB1.
7. Writes `spm1_dr4_report.out` / `.json` with the sha256 of Ou's file, of each output CSV, of the spec, and every query
   count.

## 2. Transport (A2.9) and approval

- Synchronous ADQL with `IN (...)` lists, 500 identifiers per query (A2.9 allows up to 1,999); a result of exactly the
  archive's sync cap (2,000 rows) is discarded and the batch split in two. Anonymous access (decision 2026-11-15b T3).
  Every batch result is cached in the output folder; a re-run resumes from the cache. Transport changes no row.
- Table and column names come from a spec JSON (`--spec-json`), names only; the default spec is the draft data model.
- `--release dr4` refuses any query unless `--owner-go-recorded "<text>"` is given AND the DP3 approval file
  `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md` holds a line beginning `GO SPM1`. `--print-queries`
  prints the first query of each stage and sends nothing.
- Runtime guess: ~241 cross-match queries + ~241 proper-motion queries (+ fallback), ~120,000 rows, < 20 MB.

## 3. Tests before the data (all on Gaia DR3; none says anything about DR4)

- **T1 offline** (`test_spm1_offline.py`, no network): synthetic candidate and proper-motion tables exercising nearest
  wins, the magnitude tie-break, the still-tied drop, no-row drop, gaia_source null -> all-source fallback, null in both ->
  drop, the computed-distance fallback, the no-table exact-id mode, the sync-cap split, the A2.3 column order, and that
  `sb1_curve_a2.py`'s own reader parses the file's identifiers exactly. Pass = every check passes.
- **T1 twins** (`--mutate N`): (1) farthest candidate wins; (2) the all-source table is read first. Each must make T1
  exit 1.
- **T2 archive, DR3** (`--release dr3`, spec: cross-match null -> exact id; curated table `gaiadr3.gaia_source`; no
  all-source table). All 120,309 identifiers. Pass = every star found, K4 medians 0 to 1e-9 mas/yr (Ou's columns are
  EDR3 = DR3 astrometry), and `sb1_curve_a2.py --run dr4` on the file, run in a work copy, gives the DR3 gate's curve
  (R, v_c, percentiles, edges, slopes) with largest |v_c difference| below 1e-6 km/s.
- **T3 archive transport, DR3, information**: the cross-match stage on `gaiadr3.dr2_neighbourhood` (key `dr3_source_id`,
  candidate `dr2_source_id`) for the first 2,000 identifiers. Reported: rows, candidates per star, ties. No pass line;
  it shows the cross-match query, batching and selection run against a real neighbourhood table.

## 4. What SPM1 does not do

No velocity, curve, slope or score. It does not run `sb1_curve_a2.py` on DR4 data, MWB1 or LFL1. It edits no file of
SB1, MWB1, LFL1, DP3 or the pre-registration. The A2.7 variant curve must be run from a copy of the SB1 folder, because
`sb1_curve_a2.py` writes `sb1_dr4.out/.json` next to itself and would overwrite the scored run (stated here; not fixed
here). The A2.8 measurement file for MWB1 is not built by SPM1.

## 5. Words

`SPM1 READY` if T1 passes, both twins bite and T2 passes. Otherwise `SPM1 NOT READY: <which>`. T3 adds no word.
