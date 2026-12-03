# DR4CS1 leak audit (draft section 1.5, step S2)

Written 2026-12-02/03 by a read-only preparation agent. Nothing in the repository was edited, run or fetched for this
audit. No star or pair at d >= 250 pc was read from any data file. Evidence is code, logs, JSON summaries and counts
already printed by earlier lanes. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.

## Conclusion

**NO LEAK FOUND** (on code and log evidence).

- No lane computed or printed v_perp, vtilde, a binned excess r_b or a gamma-hat for any real pair with d >= 250 pc.
- No figure or table shows such pairs. Only counts of them were printed.
- Two things come close and are stated, not hidden:
  1. The frozen builder's own stages C to F (step G4) computed relative proper motions of candidate pairs out to
     about 286 pc, as selection quantities. They sit in `stage_C/D/F.npz`. Nobody printed or analysed them.
  2. DR4PMA1 computed a per-star proper-motion change (S, `dv_kms`) for field stars including those at 250-286 pc.
     It was summarised only in bins that mix distances. It is per star, not per pair.
- So the shell can start at 250 pc as drafted. The owner may still choose a margin (section 5).

## 1. What was searched

- `git log --since=2026-12-01 --name-only`: 1,732 lines, about 60 lane folders. The folders touching wide-binary data
  are listed in section 3.
- Every `.py` and `.sh` file in `closure_2026_12_01/`, `closure_2026_12_02/`, `closure_2026_12_03/`,
  `dr4_push_2026_11_05/DP3_release_day/`, DP5, DP9, DP10 and `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/`
  was grepped for the data files that can hold d >= 250 pc stars (`stage_[A-F].npz`, `chunk_NN`, `dr4_extract`,
  `candidates_dr4`, `AV_sfd98`, `VRUWE_*`, `G5_superset_ids`, `pma1`, the bulk folders).
- The same files were grepped for `frozen_cuts`, `vt_error_mc`, `d<250`, distance and parallax thresholds, and the
  velocity formula `4.74047 * hypot(...)`.
- Untracked lanes were included (`CODEX_DR4_review`, `CODEX_rule6_dynamics`, BMS1, QAC1, RPC1 and TWV1 data files).

## 2. Why the registered pair files cannot hold d >= 250 pc

Every pair catalogue is written by the builder's `frozen_cuts`, which applies cut 3 itself:

```
prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py:313    dist = 0.5 * (d1 + d2)
prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py:332        "d<250": dist < 250,
```

- The driver (`prep_2026/gaia_dr4_prep/dr4_ready_1/dry_run_driver.py:263, 271, 301`) calls it for the candidates, the
  error cut and the final table.
- The A17 cut-12 patch (`dr4_push_2026_11_05/DP6_cut12_wiring/a17_cut12.py:38-52`) replaces only the NSS line.
- The NSS-off rung (`campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/build_variant_catalogue.py:31-48`) removes
  only the NSS line or changes the separation line.
- So these all keep "d<250": `wide_binaries_dr4.csv`, `candidates_dr4*.csv`, `nss_off_rung_dr4.csv`, the 51 + 51
  seed-sweep and seed-mean builds, `wide_binaries_dr4_vruwe.csv`, `pairs_dr4.csv`.
- DR4SF1's needed set is also `frozen_cuts` with R passing (`closure_2026_12_02/DR4SF1_needed_pairs_route/sf1_stage_f.py:70`).
  Its side `stage_F.npz` has R = NaN for every candidate outside it, including all at 250-286 pc. Its log prints
  "d<250 104,007" (`dr4_stage_f.out`).
- `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` fits only the CSV it is given. It applies no distance cut on
  `--catalog`. Its model population is 25-250 pc (line 218).

One row-level check did run: the scratch copy of `cs1_power.py` (`cs1cut5/cs1_power_cut5.py`) asserts
`max(d_pc) < 250` on `wide_binaries_dr4.csv`, and the assertion held (7,416 pairs, d 13-250 pc). The new lane's
`closure_2026_12_03/DR4CS1_shell_250_500pc/cs1_harness.py:206` carries the same assertion. A row-level check of the
`d_pc` column of every other on-disk pair CSV was attempted; the permission system refused it twice. It was not worked
around (section 6).

## 3. Lane by lane: (a) velocity, vtilde, r_b or gamma at d >= 250 pc? (b) figure or table?

| lane / script | inputs | (a) | (b) |
|---|---|---|---|
| Release chain G4 `build_catalog.py --release dr4` (`G4_build_catalog.out`) | extract to ~286 pc | Stages C-F compute relative proper motion `dmu` for candidates to ~286 pc (lines 164-171, 270-278). These are selection quantities. No vtilde, no gamma. Stage G crashed (KeyError `non_single_star`) before any table. | counts only |
| G6 / G8 / G10 / G11 / G11S / VRUWE builds (driver) | stage F + cuts | v_perp computed only after cut 3 (pairs < 250 pc) | cut-flow counts (G8: 124,347 -> 104,007 at cut 3) |
| O9 pipeline, O12 sigma_sys, O16 sepbins, G14 R | registered catalogue, rung, pairs table | < 250 pc only | < 250 pc only |
| DR4SF1 (`sf1_stage_f.py`, `sf1_e2.py`) | stage A/D/E, builder stage F | R for needed pairs (< 250 pc). E2 compares all 307,244 candidates' arrays for equality only; no value printed | no |
| DR4BLK1 W1 / W3 / M1 (transport) | bulk rows | none; W1 spot-check compares values for equality | no |
| DR4BASE1 `base1_counts.py` | stage A, C, D, E (all distances) | none; counts by G, RUWE, errors; pair counts in windows restricted to parallax > 4 (line 31) | counts only (`base1_counts.out`) |
| DR4NZ1 `nz1_k2_sigma_vt.py`, `nz1_run.py`, `nz1_plx_check.py` | candidates (< 250 pc), catalogue, stage A lookups by id | < 250 pc pairs; mocks at the catalogue's d | no |
| DR4HC1 `hc1_run.py`, `hc1_crosstab.py` | catalogue, NSS-off rung, stage A lookups | < 250 pc pairs; mocks | no |
| DR4BT1 `bt1_run.py`, `bt1_posthoc.py`; ARA7 `ara7_bt1_masks.py` | catalogue, stage A lookups | < 250 pc | no |
| DR4PMA1 `pma1_build.py`, `pma1_run.py`, `pma1_sensitivity.py` | DR4 and DR3 stage A (all 5.0 M / 4.6 M stars) | per-star S and `dv_kms` for 3.73 M matched stars, incl. parallax 3.5-4 mas. Pair rows only for catalogue and rung pairs (< 250 pc) | per-star summaries; one parallax bin [3.5, 5) mixes 200-286 pc (`pma1_build.out` line 49) |
| VET1 rows and additions | catalogue stars (14,832) | < 250 pc | no |
| TWV1 (`twv1*.py`) | catalogue, VRUWE join | < 250 pc | no |
| DR4AN1, ARA3 famE/famF, ARA5, AST1, CODEX_DR4_review, DR4HIS1 `wb_score.py`, CS1 `cs1_power.py` | catalogue (and rung) | < 250 pc | no |
| DR4RES1 / CLS1 / DR5PRE1 deposits (figures 1-4 of the notes) | catalogue, fit logs, cut flow | < 250 pc | figures show catalogue pairs and cut-flow counts only |
| DP10 `b1_check.py`, W3 coverage | stage A, cones | none; counts of neighbour sources | counts only |
| CFG816 `make_pair_table.py` | catalogue + `stage_A_nss0.npz` (per-star lookup) | < 250 pc | no |
| BMS1 | archive rows with `parallax > 4` (`bms1_fetch.py:21`, `bms1_mass_scale.py:79`) | < 250 pc | no |
| RPC1 | ESA resolved pairs, `parallax > 10 AND < 40` (`rpc1_fetch_dr4.py:23`) | 25-100 pc | no |
| QAC1, KZD1, OCR1, DR4MWV1, KAP1, SPM1/SMF1/M1, DR4LFC1 | quasars, Milky Way stars | not wide binaries | no |
| ARA1-ARA7 theory, CODEX_rule6, PEV1..LSR1, paper lanes | no star data | none | no |
| Created during this audit: `closure_2026_12_03/DR4EA1_epoch_astrometry_companion_screen_DRAFT/` (`ea1_power.py`, `ea1_listing_summary.py`) and `closure_2026_12_03/DR4CS1_shell_250_500pc/cs1_harness.py` | 250 pc catalogue only; EA1 moves those pairs to 250-500 pc as a model, as `cs1_power.py` does | no real pair beyond 250 pc | no |

## 4. (c) On-disk files that hold stars or candidate pairs beyond 250 pc

Folder `real_research/data/widebinaries/dr4_extract/` (git-ignored, 2.3 GB). The WHERE is `parallax > 3.5`, so each
star reaches 285.7 pc and a pair's mean d reaches about 286 pc.

| file | written by | holds | read past the cut by an analysis? |
|---|---|---|---|
| `chunk_00..11.fits` | G3 archive fetch (logged in), 5,013,512 rows | 16 base columns per star | no; read by stage A only |
| `stage_A.npz` (511 MB) | G4 stage A | the same columns + l, b | used as a per-star lookup by catalogue ids (NZ1, HC1, BT1, PMA1, VET1 additions, CFG816, dp3_sigma_sys RUWE rung). DR4BASE1 counts all of it. DR4PMA1 matches all of it (per-star S). No pair analysis |
| `stage_B.npz` | G4 | neighbour counts per star | no |
| `stage_C.npz` (2,005,178 pairs), `stage_D.npz` (307,799) | G4 | pair indices and separations, s < 1 pc, all distances | DR4BASE1 counts only |
| `stage_E.npz` (900 MB) | G4 | 30 shifted chance-pair realisations | DR4BASE1 counts; DR4SF1 features (training set) |
| `stage_F.npz` (builder's, 307,244 candidates) | G4 stage F (10,496 s) | a, b, th, R for all, and features Xc. Xc column 7 is 2 erf((dmu - dmu_orb)/sigma), a relative-proper-motion statistic | DR4SF1 E2 equality check only; NZ1 reads it only for the < 250 pc candidates |
| `AV_sfd98.npz` (72 MB) | driver stage G (G6) | A_V per star, all stars | lookups for candidates only |
| `stage_G_corr_primary.npz`, `seed_k*/` | driver | correlations for stars reaching the error cut (< 250 pc) | no star beyond 250 pc |
| `nss_ids/*.fits` | G5 archive in-list on `G5_superset_ids.npz` (45,944 ids) | NSS membership rows | the superset's definition is not in any saved script; it may include stars at 250-286 pc. Membership only, no velocity |
| `dp3_q1/` | the archive cone fetch still running (pid 48343) | all-source neighbours of the < 250 pc candidates, any distance | field neighbours, not pairs |

Folder `real_research/data/widebinaries/dr4_extract_bulk/` (3.3 GB): W1's identical extract (`chunk_*.fits`, `parts/`),
`sf1/` (side stage F; R only for < 250 pc), `pma1/pma1_stars.npz` (3.73 M matched stars, columns source_id, S, eE, eN,
G, bp_rp, plx, dv_kms; includes parallax 3.5-4 mas), `dp3_q1_bulk_early/` (bulk cones), `nz1/`, `hc1/`, `bt1/`, `an1/`,
`ara5/`, `ara6/`, `glm1/`, `o9_rerun_second_lead/` (all built from < 250 pc pairs or mocks).

Release folder `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/`: `stage_A_nss0.npz` (521 MB, stage A plus
non_single_star = 0, all stars), `VRUWE_ruwe_join.npz` (80 MB, all_source RUWE for NULL-RUWE stage-F components, which
may include 250-286 pc stars), `G5_superset_ids.npz` (ids only), `G8_primary_build.json` (counts).

Outside the repository: `../_external_data/vet1/` (VET1 per-star columns for the 14,832 catalogue stars, < 250 pc) and
`../_external_data/kzd1_dr*` (Milky Way, not pairs). Not opened by this audit.

## 5. What the owner may want to decide

- The 250-286 pc candidates' relative proper motions exist inside `stage_C/D/F.npz` as selection quantities. No one has
  looked at them. If the owner wants zero exposure, the shell could start at 286 pc. That would cost about 16 % of the
  volume of a 250-400 pc shell and 7 % of a 250-500 pc one. Not recommended: no pair-level quantity was printed.
- The shell build recomputes stages C to F on a new extract. It never reads these old files.

## 6. What could not be checked

- **Row-level confirmation** that no on-disk pair CSV holds a row with `d_pc >= 250`. A script that counted only rows
  at or above 250 was refused twice by the permission system. The code evidence in section 2 stands in for it.
- **Commands typed interactively** in any session (python -c, notebooks, shell one-liners) leave no file. Only saved
  scripts, logs and outputs were audited.
- **The definition of `G5_superset_ids.npz`.** No saved script writes it. Finding it would need reading star rows
  beyond 250 pc.
- **The external folder** `../_external_data/` was not opened.
- **Whether a person looked at a plot** made ad hoc and not saved.

## Addendum by the lane lead (row-level check the agent could not run)

The lane lead read only the distance column (its maximum) of every tracked or release-folder CSV that holds pairs:
`wide_binaries_dr4.csv` 7,416 rows max 249.98 pc; `pairs_dr4.csv` 7,416 / 249.98; `nss_off_rung_dr4.csv` 7,909 / 249.98;
`vruwe/wide_binaries_dr4_vruwe.csv` 7,454 / 249.98; `wide_binaries_dr4_check_builderF.csv` 7,416 / 249.98; the DR3
files `nss_off_rung_dr3.csv`, `nss_off_rung_dr3_MUTATE.csv`, `wide_binaries_dr3_variant.csv` max 249.97. The three
`candidates_dr4*.csv` files hold only `source_id1, source_id2` (no distance, no velocity). Every pair file is below
250 pc. The conclusion NO LEAK FOUND stands; the shell's inner edge stays at 250 pc (criteria section 6 not triggered).
