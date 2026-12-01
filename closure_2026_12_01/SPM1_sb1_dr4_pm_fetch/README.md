# SPM1: the fetch that builds SB1's Gaia DR4 proper-motion file (release-day runbook)

Criteria `FROZEN_CRITERIA.md` (8f257831ae, committed alone first); departures `DEPARTURES.md`. Implements SB1
`AMENDMENT_A2.md` (deposited, DR4OC1 v1.1, DOI 10.5281/zenodo.24640777) and adds no rule.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## Files
- `spm1_fetch_pm.py`: the fetch (A2.1 counterpart, A2.2 table order, A2.3 file, A2.5 K4, A2.6 counts, A2.7 single file).
- `test_spm1_offline.py` (T1, 16 checks) and its outputs, twins `--mutate 1|2`.
- `spm1_t2_curve_check.py` (T2 second half): the archive file through `sb1_curve_a2.py`'s DR4 path, in a work copy,
  against the DR3 gate curve.
- `rehearsal_dr3/`: T2 and T3 reports (the CSVs and query caches stay outside the repo; their sha256 are in the reports).

## On 2026-12-02 (archive opens 12:00 CET = 06:00 EST)

Paths: `OU` = Ou+24's FITS (`_external_data/ou24_supplement/spec_plx_dr17_kin_output_new_solar6d_all_AP.fits`, sha256
02c932028149e5d4...); `OUT` = `_external_data/sb1_dr4/` (outside the repo). Run from the repo root.

1. **Names.** Read ESA's published DR4 data model for `dr3_neighbourhood` (expected `dr3_source_id`, `source_id`,
   `angular_distance`, `magnitude_difference`), `gaia_source` and `all_source_astrometry` (the five proper-motion
   columns, `ra`, `dec`). If any table or column is renamed, write a spec JSON with the new names only (same shape as
   `SPECS["dr4"]` in the script) and pass `--spec-json`. A missing cross-match table is `"xmatch": null` (exact-id mode,
   stated in every output). A missing distance or magnitude column is `null` (the A2.1 position / G-magnitude fallback).
2. **Print the queries, send nothing:**
   `python3 -B closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/spm1_fetch_pm.py --catalog OU --release dr4 --out-dir OUT --print-queries`
3. **Approval.** The owner says yes in chat to: tables `gaiadr4.dr3_neighbourhood`, `gaiadr4.gaia_source`,
   `gaiadr4.all_source_astrometry` (fallback only); 120,309 identifiers; ~241 + ~241 synchronous queries of 500 ids
   (plus fallback); ~120,000 rows, < 20 MB; anonymous. The session then writes a line beginning `GO SPM1` into
   `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md`. Without it the script exits 10.
4. **Fetch** (resumable; cached batches are not re-sent):
   `caffeinate -i python3 -B closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/spm1_fetch_pm.py --catalog OU --release dr4 --out-dir OUT --owner-go-recorded "<GO line>"`
   Exit 0 = K4 PASS; exit 3 = K4 FAIL (check the transport, never the rule; A2.5).
5. **Scored curve:** `python3 -B closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py --catalog OU --run dr4 --pm OUT/sb1_pm_dr4.csv`
   (sha256 of the script must be 4b431be2...; it writes `sb1_dr4.out/.json` next to itself).
6. **A2.7 variant, no weight:** copy `sb1_curve_a2.py` and `ou24_table1.json` to a work folder and run it there with
   `--pm OUT/sb1_pm_dr4_single.csv`; never in the SB1 folder (it would overwrite the scored `sb1_dr4.*`).
7. Copy `OUT/spm1_dr4_report.out/.json` into this folder. A2.8's MWB1 file and the MWB1 / LFL1 scoring are separate
   steps (not built here).

## Rehearsal status (2026-12-01, Gaia DR3 only; says nothing about DR4)
See `RESULT.md`.
