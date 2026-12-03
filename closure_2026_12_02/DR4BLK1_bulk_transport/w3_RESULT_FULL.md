# DR4BLK1 W3, check C7 in full (2026-12-03): TRANSPORT IDENTICAL

**TRANSPORT IDENTICAL.** The archive's neighbours file and W3's bulk neighbours file hold the same 5,734,681
(pair_id, comp, source_id) rows for the same 8,769 candidate pairs, with zero value differences in every column.

This is the full comparison that `w3_RESULT.md` and the registered result said was owed "when the archive fetch ends".
It is a transport check only. It changes no registered word or number: the registered labels stay UNDECIDED.
kappa = 1/2 FITTED; footings never pooled; nothing adopted.

## What was compared

- **Archive file.** `real_research/data/widebinaries/dr4_extract/dp3_q1/q1_dr4_all_neighbours.fits`
  - sha256 `248154ad...047e019d` (equals its manifest)
  - 9,589 queries, ended 2026-12-03T22:06:16Z
  - manifest `manifest_q1_dr4_all.json` in the release folder
- **Bulk file.** `real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk_early/q1_dr4_all_neighbours.fits`
  - sha256 `b38ba840...b9b140e7` (equals its manifest)
  - manifest `w3_manifest_q1_dr4_all_EARLY.json`
- **Same inputs.** Both manifests name the same pairs file (sha256 `9c7cbfde...a165b04e`, 8,769 pairs) and the same
  plan (`139a00ae929e6229`).
- **Tool.** `w3_spotcheck.py --full`, unmodified. Its module-hash check passed.

## Results

| check | word | numbers | file |
|---|---|---|---|
| C7 full | TRANSPORT IDENTICAL | 5,734,681 / 5,734,681 rows; only in the archive 0, only in the bulk 0; value differences 0 in all 9 columns (NULL G compared as NaN = NaN) | `w3_spotcheck_FULL.out` |
| missing local-extract sources | SAME ENTRIES | archive 2,142 entries (1,190 unique ids), bulk 2,142 (1,190); 2,142 / 1,190 in common; 0 in one list only | `w3_full_missing_ids_FULL.json` |
| DP10 class of the archive's 2,142 | all ESA-added | env 2,142, main 0, crowded 0 | `w3_full_missing_ids_FULL.json` |
| twin 1: one pmra moved by one unit in the last place | BITES | TRANSPORT DIFFERS, pmra 1 | `w3_full_twin1_FULL.out`, `w3_spotcheck_FULL_TWIN1.out` |
| twin 2: one finite G set to NULL | BITES | TRANSPORT DIFFERS, phot_g_mean_mag 1 | `w3_full_twin2_FULL.out`, `w3_spotcheck_FULL_TWIN2.out` |
| twin of the id comparison: one archive entry dropped | BITES | ENTRIES DIFFER (2,141 vs 2,142) | `w3_full_missing_ids_FULL_MUTATE1.json` |

## The missing-source check

- **Where DP10's list came from.** DP10 (`DP10_check_bulk_EARLY.json`) wrote counts only, not ids.
- **How the list was rebuilt.** `w3_full_missing_ids.py` rebuilds the list on both files by DP10's own code, imported
  unmodified:
  - the fetcher's `plan_pairs`
  - `local_in_cones`
  - `b1_check.classify`
- **Bulk file.** The rebuilt bulk list equals the 2,142 entries recorded in the bulk manifest
  (`local_extract_missing_ids`).
- **Archive file.** Its missing list is the same set, entry for entry.

## Recorded as seen, not explained

- **Raw rows without G.** The two manifests differ on this count: archive 155,931, bulk 147,206.
  - These are pre-cone rows, so they are not in the compared files.
  - Exact-cone rows without G agree: 173,705 in both.
- **The fetcher's `rows_raw_unique` line.** It prints 10 for both transports. That is the same value from the same
  unmodified fetcher code; it was not investigated here.

No difference was found, so no pair of the registered catalogue of 7,416 pairs could change its third-star cut. The
cut was not run.

## Release-folder files

- **`manifest_q1_dr4_all.json`.** No home path, name or e-mail address was found. It was committed with this result
  (5,355 bytes, sha256 `e142fd27...5ad7f04`).
- **`G7_q1_fetch.out`.** Not committed: Python tracebacks inside it (around line 243) contain this machine's home path.
  - It stays excluded, as `EXCLUDED_FROM_GIT.md` already lists it.
  - sha256 `2d8b0ac0...20aef41`, 51,924 bytes.
  - It was not edited.

Compute: full comparison 18 s, peak 5.7 GB; id comparison 7 s, peak 2.7 GB; at nice 17; no network.
