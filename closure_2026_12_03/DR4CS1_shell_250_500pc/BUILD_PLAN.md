# DR4CS1 build plan: the 250 <= d < D_out shell, built as the registered chain built the 250 pc catalogue

Written 2026-12-02/03 by a read-only preparation agent. No repository file was edited, no network was used, no star
beyond 250 pc was read. Every number for 12-02 comes from a committed log, JSON or RESULT file named beside it. Every
number for the shell is an estimate. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.

Status found on disk while this was written: the owner chose **D_out = 500 pc** (decision 2026-12-02r) and approved the
fetch under the frozen GO line (decision 2026-12-02s), to be recorded after the leak audit is committed. The frozen
criteria are `closure_2026_12_03/DR4CS1_shell_250_500pc/FROZEN_CRITERIA.md`. The 400 pc column is kept for scale only.

Only two things change from the registered chain:
- cut 3: `250 <= d < D_out` in place of `d < 250`;
- the base-extract WHERE: `parallax > 1000 / (1.143 D_out)`, i.e. **2.187 mas for 400 pc, 1.750 mas for 500 pc**
  (the same 14 % margin as 3.5 mas for 250 pc; `prep_2026/gaia_dr4_prep/catalog_builder/fetch_extract.py:13-18`).
  The WHERE keeps only a lower bound, as registered, so the new extract also holds every star of the old one.

Everything else stays: the 16 SELECT columns, `parallax_over_error > 5`, `parallax_error < 2`, `phot_g_mean_mag IS NOT
NULL`, `|b| > 10`, the Sigma_18 query, every cut, the estimator, the scorers.

## 0. Ground rules for the new lane (call it `closure_2026_12_0X/DR4CS1_shell_build/`)

- **Frozen files are never edited.** Every change is (i) a parameter, (ii) import-and-wrap, or (iii) a patched copy in
  the lane folder with its diff recorded, or a source-text patch at run time in the style of
  `dr4_push_2026_11_05/DP6_cut12_wiring/a17_cut12.py` (replace one exact line, refuse unless found exactly once,
  register in `linecache`).
- **Never run `build_catalog.py --release dr4` or the driver with their default paths.** Both hard-code
  `REPO/real_research/data/widebinaries/dr4_extract/` (`build_catalog.py:525`, `dry_run_driver.py:71-73`). The
  builder's `cached()` (line 501) would silently load the 250 pc `stage_*.npz` files there. The builder also writes its
  report into the frozen folder (`build_catalog.py:642`). Use a side root, as DR4SF1 did (`sf1_build.py:123`:
  `BC.REPO, BC.HERE = side, rep`), and assert the side path is not the live path (`sf1_stage_f.py:52`).
- **Data folder for the shell:** `real_research/data/widebinaries/dr4cs1_shell/`, laid out as a side root, so the
  extract sits at `dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/`. Write `.gitignore` (`*` and
  `!.gitignore`) first: a new folder there is **not** ignored today (checked with `git check-ignore`).
- **Do not touch** `real_research/data/widebinaries/dr4_extract/` (the archive cone fetch, pid 48343, is still writing
  `dp3_q1/`), `dr4_extract_bulk/` (12-02 W1/W3/SF1 products), or `../_external_data/`.
- **First gate of the new wrapper (before any shell data):** with the shell patch switched off, rebuild the 12-02
  catalogue from the 12-02 inputs through the new code (side root, bulk correlation cache, offline). It must reproduce
  `wide_binaries_dr4.csv` sha256 `43badf73ec687097...` (7,416 pairs). This proves the wrapper, the correlation route
  and the sealing split change nothing but cut 3.

## 1. Stage by stage

Times are UTC on 12-02. "Measured" = from the files named. Machine: 16 cores, 64 GB RAM, 282 GiB free now.

### 1.1 Base extract (G3 / W1)

- **12-02, as run.** Primary: the archive fetch, logged in (DP9), `caffeinate -i nice -n 10 python3 -B
  dr4_push_2026_11_05/DP5_dr4_fetchers/fetch_extract_dr4.py --release dr4 --manifest
  prep_2026/gaia_dr4_prep/catalog_builder/manifest_dr4.json --owner-go-recorded "<GO G3 line>"`
  (`dr4_release_day.sh:189`; queries printed by line 187 into `release_2026_12_02/G3_queries.adql`). 5,013,512 rows
  (`G3_fetch_extract.out`), about 1.7 h after nine refused starts. Bulk twin: `python3 -B
  closure_2026_12_02/DR4BLK1_bulk_transport/w1_extract.py {b4|pilot|audit|run|assemble} --workers 4`; run 28.6 min,
  **87.87 GB** transferred, peak RSS 1.31 GB, phase 2 in 2,168 of 6,100 row groups, same 5,013,512 rows; spot-check
  TRANSPORT IDENTICAL on chunks 00-02 (`w1_RESULT.md`).
- **Hard-coded:** `fetch_extract_dr4.py:26-27` (WHERE, `parallax > 3.5`), `:28` (Sigma_18 WHERE, `parallax > 1`);
  `G3_queries.adql` (12 queries with `parallax > 3.5`); `w1_extract.py:38` (ADQL path), `:40` (OUT =
  `dr4_extract_bulk`), `:43` (CAP 150 GB), `:48-49` (`WHERE_IMPL`), `:84` (assert WHERE equals the file), `:153` (clause
  c1 `p > 3.5`), `:492` (independent B3 WHERE `> 3.5`), `:594` (labels); `catalog_builder/fetch_extract.py:43-44`.
- **Wrapper:** W1 takes no WHERE parameter. Use a **patched copy** `w1s_extract.py` with the diff recorded: the
  threshold, OUT, CAP (about 175 GB), the ADQL file (a new `CS1_queries.adql` printed by `fetch_extract_dr4.py
  --print-queries` from a patched copy, or written by the lane), and **two extra phase-2 columns read into a separate
  file**: `parallax_pmra_corr`, `parallax_pmdec_corr` (for stage G). Optional in the same scan: `rv_nb_transits`,
  `rv_renormalised_gof` (VET1). Keep the 12 chunk files at exactly the registered 16 columns.
- **Reruns of its checks:** B1-B5, twins T1/T2, B4 on the new columns (W1's B4 audited only 18 columns;
  `vosi_tables.xml` lists the two correlations as `float` in `gaiadr4.gaia_source`, 123 columns), and an offline
  spot-check: the shell extract restricted to `parallax > 3.5` must equal the 12-02 extract (row set and values).
- **Inputs:** the bulk listing (`dr4_extract_bulk/listing/`, reusable, sha256 recorded), `vosi_tables.xml`.
- **Outputs:** `chunk_00..11.fits`, `sigma18_hpx7.fits`, `manifest_dr4_bulk.json`, `corr_extract.npz` (source_id,
  two correlations, float32), `parts/`.
- **Estimate.** Rows: 12-20 M (400 pc), 20-40 M (500 pc). Pure volume gives 4.1x and 8x; disc thinning at |b| > 10 and
  the `parallax_over_error > 5` limit on faint stars lower it. Transfer: phase 1 reads the same five columns of every
  file as on 12-02; phase 2 is needed in nearly every row group at these thresholds, so the read approaches W1's
  measured worst case **143 GB**, plus about 10-15 GB for the two correlation columns: **125-150 GB (400), 140-160 GB
  (500)**. Wall: 0.5-1.0 h at 4-8 connections. Peak RSS about 1.5 GB. Disk: chunks + parts + correlations about 2.5-4 GB
  (400), 4-8 GB (500).
- **Main risk:** W1's hard cap (150 GB) stops the run near the end. Set the new cap before the pilot; run the pilot
  first.

### 1.2 Builder stages A to D

- **12-02:** `caffeinate -i nice -n 10 python3 -B prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py --release dr4`
  (`dr4_release_day.sh:192`). Measured (`G4_build_catalog.out`): A 4 s (5,013,512 sources), B 57 s (4,943,649 kept),
  C 43 s (2,005,178 pairs), D 3 s (307,799 pairs). Peak memory not logged. Files: `stage_A.npz` 511 MB, B 40 MB,
  C 48 MB, D 7 MB.
- **Hard-coded:** extract path (`:525`), 12 chunks (`:86`, `:539`), the report path (`:642`). No distance in A-D.
- **Wrapper (import and wrap):** import `build_catalog as BC`, set `BC.REPO` to the side root and `BC.HERE` to the
  lane's report folder, then run `main()`'s lines 537-564 as written (A, B, C, D through `BC.cached`). Do not call
  `main()`: it would go on into stages E-G.
- **Estimate:** A under 2 min, 2-4 GB file, 8-10 GB peak during the concatenation (40 M rows x ~100 B, twice).
  B 10-60 min. C 10-40 min, giving maybe 20-60 M pairs at s < 1 pc. D minutes, 3-9 M cleaned candidates. These pair
  counts are the most uncertain numbers in this plan: chance pairs per star grow roughly as parallax^-5 at the faint
  end, so 10-30x is a guess. **Run A-D and one realisation of E as a pilot and print the counts before committing to E
  and F.** The pilot reads no pair velocity (the stage-C proper-motion test is a selection, as on 12-02).
- **Main risk:** memory in B/C with 15 forked workers beside other jobs. Use `BC.NPROC` (module value) to cap workers.

### 1.3 Builder stage E (30 shifted realisations)

- **12-02:** inside G4, 998 s, 1.25 M chance pairs per realisation, 37.57 M in all (`dr4_stage_f.out`); `stage_E.npz`
  900 MB.
- **Problem at shell size:** `_e` (`build_catalog.py:567-581`) keeps all 30 realisations in one dict and saves one npz.
  At 10-30x it is 0.4-1.1 billion pairs, 10-27 GB in RAM and on disk.
- **Wrapper (patched copy of `_e`, diff recorded):** loop r = 0..29 with the same calls (`BC.pair_search(S, keep,
  shift=True, seed=r + 1)`, `BC.orient(..., dedup=False)`) and the **same sequential** `rng = default_rng(BC.SEED)`
  mask draws, saving one file per realisation and freeing memory. Gate: on the 12-02 extract it must reproduce
  `dr4_extract/stage_E.npz` array for array, bit for bit.
- **Estimate:** 1.5-4 h (400), 2.5-8 h (500); peak about 5-10 GB per realisation; disk 4-10 GB (400), 10-27 GB (500).
- **Main risk:** wall time; disk if realisation files are kept after stage F (they may be deleted after F with their
  sha256 recorded; G10 in g-only mode does not need them).

### 1.4 Stage F: chance-alignment scores by the needed-pairs route (DR4SF1)

- **12-02:** `python3 -B closure_2026_12_02/DR4SF1_needed_pairs_route/sf1_stage_f.py --release dr4 --side
  real_research/data/widebinaries/dr4_extract_bulk/sf1/dr4_run --needed wide` (`sf1_run.sh:46`), 4 processes at nice
  10. **979 s**: 99 s for the features of 37,572,295 chance pairs, 582 s for the candidate density of all 307,244
  candidates, about 400 s for the chance density of the 13,131 needed pairs (`dr4_stage_f.out`). The builder's own
  full stage F took **10,496 s** (`G4_build_catalog.out`). E2: R bit-equal on 13,131 of 13,131 (`e2_dr4.json`).
- **Density map:** `sigma18_hpx7.fits` (HEALPix level 7 counts of stars with `parallax > 1 AND parallax_over_error > 5
  AND parallax_error < 2 AND G < 18`, all sky). Its WHERE does not involve the extract threshold, so it is **the same
  map for the shell**; W1-shell rewrites it in the same scan and its sha256 must equal `28588a48...`. No rebuild needed.
- **Hard-coded:** `sf1_stage_f.py:49-50` (live and side paths built from `REPO`), `:54` (loads the whole `stage_E.npz`),
  `:70` (needed set from `BC.frozen_cuts`, which carries `d<250`), `:78-79` and `:90` (all 30 feature arrays in RAM,
  then one `vstack`), `:85-87` (candidate density for **every** candidate).
- **Wrapper: a patched copy `sf1s_stage_f.py` with three recorded changes:**
  1. the needed set uses the shell-patched `frozen_cuts` (section 1.8);
  2. the candidate density Nc is computed only for the needed rows of each fold (same folds, same training rows; each
     query is scored independently, so the needed rows' values are unchanged; DR4SF1 already relied on this for Ns);
  3. the chance density is the sum over chunks of the training set (per realisation, or 50-100 M rows per chunk),
     each chunk with the builder's own `kde_density(train_chunk, query, len(train_chunk))`, divided by 30. This is the
     same sum of kernels, but sklearn's tree tolerance (`rtol=1e-4`) makes it equal only to tolerance, not bit for bit.
  Gate on 12-02 data: (2) bit-equal on the 13,131 needed pairs; (3) |dR|/R below 1e-3 on all 13,131 and the same
  `R < 0.01` verdict for every one (12,750 below).
- **Chunking by sky region:** not supported anywhere. It is also not the natural split: the features carry no
  position except Sigma_18, so the KDE is global. Chunk over training rows (exact sum) and query rows (exact).
- **Estimate:** needed pairs about 19 k (400) and 33 k (500) (12-02: needed / final = 1.77). Features 0.2-0.8 h;
  Nc on needed rows minutes; Ns 1-4 h (400), 2-8 h (500) on 4-8 processes (query count up 1.5-2.5x, training set up
  10-30x). Peak about 8-15 GB per process with 50-100 M-row chunks. Output `stage_F.npz` 0.3-1.5 GB.
- **Main risk:** memory and time of the chance KDE; the tolerance (not bit) equivalence needs the owner's word.

### 1.5 Cut 12: the multiple-star tables (G5)

- **12-02, how the ids were obtained:** archive in-list queries, not bulk. `DP5 fetch_nss_dr4.py --transport inlist`
  (parallel, departure D3) on `G5_superset_ids.npz` (45,944 ids), 115 queries per one-source table and 230 per
  two-source table, 19 tables (the 16 counted by A17_primary under "A, every table", plus the diagnostic
  `nss_masses`, `nss_multiplicity`, `optical_pair`), 0 truncated (`G5_fetch_nss_parallel.out`,
  `dr4_extract/nss_ids/nss_fetch_report.json`), about 1.3 h with two failed runs. `SELECT DISTINCT solution_type` on
  the two resolved-pair tables first (`G5_solution_type_distinct.json`). The builds read them through
  `dp6_with_a17.py` and the manifest's `cut12_nss.id_files`.
- **Bulk route for the shell (new product "W2", never built on 12-02):** the DR4BLK1 criteria reserve W2 for exactly
  this (`FROZEN_CRITERIA.md` section 2; its specifics need a dated addendum before code). Read, for every row of each
  of the 19 tables, only the columns `cut12_nss_union.adql_nss()` selects (`dr4_ready_1/cut12_nss_union.py:156`):
  `source_id`, `source_id_secondary` for the two-source tables, and `solution_type` where the table has it. Filter
  locally to the shell's superset ids with the same matching (both id columns for two-source tables, union, drop
  identical rows). Write id files in the format `fetch_nss_dr4.py` writes, and a new manifest copy whose
  `cut12_nss.id_files` points at them.
- **Check available offline:** filter the bulk rows to the 12-02 `G5_superset_ids.npz` and compare with the 19
  archive id files of 12-02. Equality = TRANSPORT IDENTICAL for W2.
- **Bulk products (root listing saved on 12-02 at `../_external_data/sb1_dr4_bulk/listing/root_catalogue_sizes.txt`):**
  `Non-single_stars/` holds `nss_acceleration_astro` 1.2 GB, `_supp` 63 MB, `nss_multiple_orbits` 128 MB, `_supp`
  43 MB, `nss_non_linear_spectro` 66 MB, `nss_resolved_pair` 8.4 GB, `_supp` 95 MB, `nss_two_body_orbit` 2.7 GB,
  `_supp` 139 MB, `nss_vim_fl` 38 MB, `nss_masses` 171 MB, `nss_multiplicity` 2.3 GB, `optical_pair` 207 MB;
  `Performance_verification/` holds `bh_two_body_orbit`, `resolved_pair_orbit`, `rv_combined_orbital_solutions`,
  `rv_constrained_multiple_systems`, `rv_constrained_single_systems` (each under 0.3 MB); `Spectroscopy/` holds
  `rvs_two_body_orbit` 99 MB. All 19 tables exist in bulk: 15.7 GB whole.
- **Estimate:** `nss_resolved_pair` alone has about 22.8 M rows (sum of `G5_solution_type_distinct.json`). Id columns
  only: **1-5 GB (at most 15.7 GB whole), under 0.5 h**, the same for 400 and 500 pc. Disk under 1 GB.
- **Main risk:** the exact sub-folder names under each product are not in the saved listing; read each product's
  `_MD5SUM.txt` and `_data_file_sizes.txt` first, as W1 and W3 did.

### 1.6 Cut 13: neighbour cones (G7 by the W3 route)

- **12-02:** candidates from G6 (driver `--cut13 extract-builder --dump-candidates`), then `python3 -B
  closure_2026_12_02/DR4BLK1_bulk_transport/w3_cones.py --stage-a real_research/data/widebinaries/dr4_extract/stage_A.npz
  --pairs-csv <candidates_dr4_EARLY.csv> --spec-json release_2026_12_02/spec_dr4.json --tag dr4_all --out-dir
  real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk_early --manifest
  closure_2026_12_02/DR4BLK1_bulk_transport/w3_manifest_q1_dr4_all_EARLY.json` (form from `w3_RESULT.md`; paths from
  the manifest). Then DP10 `b1_check.py` (missing local sources: 2,142, all ESA-added; decision 12-02d item 1).
- **Measured per candidate pair (8,769 pairs, `w3_cones_EARLY.out`, manifest):** 146,177 units (16.7 per pair),
  971,096 level-12 pixels (111 per pair), 199 deg2; **11.85 GB** (1.35 MB per pair) in 30,465 GETs, 308 s; 5,734,681
  exact rows (654 per pair); peak RSS 6.11 GB (single assembly). C7 archive spot-check TRANSPORT IDENTICAL (433,096
  rows over 1,047 pairs).
- **Scaling.** The cone radius is 30 kAU at the primary's distance: 168" at the 12-02 median 179 pc, 87" at 343 pc
  (volume median of 250-400), 72" at 416 pc (250-500), plus the 30" margin and pixel granularity. Units per pair fall
  to about 6.8 (400) and 5.5 (500). Pairs reaching cut 13: about 9-13 k (400) and 15-23 k (500) (12-02: 1.18 x the
  final count; the shell's vtilde-error and A_V losses are larger). So **60-90 k units, 5-12 GB (400); 85-125 k
  units, 7-16 GB (500)**, 5-20 min, 4-7 GB RSS (chunked mode above 5 M raw rows). This is well below the draft's
  30-80 GB. W3's projection gate prints the exact bytes before any data page is read; that number governs.
- **Hard-coded:** `w3_cones.py:46` (footer cache in `dr4_extract_bulk/w3_footer_cache`, reusable: 513 MB already
  cached), `:697` (cap 50 GB, counted over sessions). The radius comes from each pair's parallax, not from a
  distance constant.
- **Wrapper:** none needed; W3 takes every path as a parameter. Pass `--out-dir` and `--manifest` in the shell folder
  and a fresh `--cap-gb`.
- **Main risk:** DP10's "missing local source" classification on a deeper extract; any non-ESA-added missing source
  stops the chain (decision 12-02d).

### 1.7 Stage G: correlations and the vtilde-error cut; extinction

- **12-02:** the G8 build read correlations from `dr4_extract/stage_G_corr_primary.npz`, filled by the driver's
  synchronous archive fallback (`G8_primary_build.json`: `correlation_transport` sync, `from_cache` true). The cache
  was pre-filled synchronously before G11S. A_V: `av_sfd98` (`build_catalog.py:394-414`) on the whole extract, cached
  as `dr4_extract/AV_sfd98.npz` (72 MB), from the local SFD98 maps in `real_research/data/dustmaps/` (offline).
- **Bulk route:** write `stage_G_corr_primary.npz` in the side extract folder from W1-shell's `corr_extract.npz`, as
  float32 (the archive's type), with every star of the extract. Run the build in the same transport mode as 12-02
  (`--corr-transport sync`; the cache covers every id, so no query is made) under a socket guard installed by the
  wrapper. Do **not** use the driver's offline path: `offline_correlations` (`dry_run_driver.py:201-225`) returns
  float64 and sets 0 for an uncovered id, which can change the Monte Carlo error by a last bit. DR4SF1 wrote a
  bulk-answer stand-in for the builder's query (`sf1_build.py:35-58`) but never ran it.
- **Check offline:** the bulk correlations must equal the 12-02 archive cache for every star in it.
- **Estimate:** correlations come free with the extract. A_V for 12-40 M stars: 5-20 min, 0.2-0.6 GB. The error cut's
  Monte Carlo (212 trials) on 10-30 k pairs: under 2 min.
- **Main risk:** none beyond the precision point above.

### 1.8 The final CSV (G8): driver with cut 12, cut 13 and the shell cut

- **12-02:** `nice -n 10 python3 -B dr4_push_2026_11_05/DP6_cut12_wiring/dp6_with_a17.py --a17-manifest
  <release>/manifest_dr4.json --report-json <release>/G8_a17.json -- prep_2026/gaia_dr4_prep/dr4_ready_1/dry_run_driver.py
  --release dr4 --manifest <release>/manifest_dr4.json --allow-network --cut13 cones-literal --neighbours-manifest
  <release>/neighbours_manifest_dr4.json --out-csv <release>/wide_binaries_dr4.csv` (`dr4_release_day.sh:217`), with
  `--stage-dir real_research/data/widebinaries/dr4_extract_bulk/sf1/dr4_run/real_research/data/widebinaries/dr4_extract
  --corr-transport sync` as `G8_primary_build.json` records. The exact argv was not logged. 7,416 pairs, sha256
  `43badf73...`; rebuilt on the builder's own stage F, byte-identical (`G8_check_builderF.json`).
- **The shell patch (one line, source text, recorded):**
  ```
  -        "d<250": dist < 250,
  +        "250<=d<D_OUT": (dist >= 250) & (dist < D_OUT),
  ```
  in `frozen_cuts` (`build_catalog.py:332`), with D_OUT a literal (400 or 500). Install it on `BC.frozen_cuts`
  **before** `a17_cut12.install()`, which captures the current function as its original (`a17_cut12.py:81-84`), and
  register the patched source in `linecache`, so A17's patch and `build_variant_catalogue.patched_frozen_cuts`
  (NSS-off rung) compose on top. No code of the release chain or of the 12-02/12-03 lanes reads the key `"d<250"`
  (grep; only two older scripts under `real_research/` mention it, outside the chain).
- **Wrapper (import and wrap):** do not use `runpy` (DP6's launcher) for the driver. Import `dry_run_driver as D`, set
  `D.REPO` to the side root (it builds `extract_dir` from it), call `D.init(allow_network=True)` then a socket guard,
  install the shell patch, then `a17_cut12.install(<shell manifest>)`, build the `ConeTable` from the shell cones,
  and call `D.run("dr4", "primary", "cones-literal", manifest, True, stage_dir=<shell side F>, cones=...,
  missing_cones="error", dump_candidates=..., corr_transport="sync")`. `D.run` returns the CSV bytes **in memory**;
  the wrapper splits them (section 2, item 6) before anything is written.
- **Estimate:** under 5 min, 3-5 GB RSS. Output: 6-9 k pairs (400), 11-16 k (500) before the unmodelled losses.
- **Main risk:** composing three source patches; test each composition on 12-02 data (the first gate in section 0).

### 1.9 After unsealing only: frozen pipeline, DP8 r_b, sigma_sys ladder

These steps fit or bin velocities. They run once, inside the scoring run of draft step S8.

- **O9 pipeline (12-02):** `nice -n 10 python3 -B prep_2026/gaia_dr4_prep/wide_binary_pipeline.py --catalog <PRIM>`
  (`dr4_release_day.sh:223`), then the fit-line grep, `amdt14_distances.py`, `arm_c_rows.py`. About 35-40 s per fit,
  3.96 GB peak (DR4PAR1; G10 log). Hard-coded: the model population is 25-250 pc (`wide_binary_pipeline.py:218`,
  `:231`, `:273`, called at `:633` and `:643`); the cut table text says `< 250 pc (plx > 4 mas)` (`:167`). Run it
  **unchanged** (draft section 2(a)); its Newton reference then carries 250 pc noise, which the draft's own mocks
  correct.
- **O16 DP8 r_b (12-02):** `python3 -B dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py --catalog <PRIM>
  --out-json <OUT>/sepbins_dr4.json --tag "..."` (`dr4_release_day.sh:291`). Seconds. Hard-coded: its model population
  `wbp.make_population(1,500,000)` with the default 25-250 pc (`dp8_sepbins.py:47`). Run unchanged.
- **G10 seed sweep (sigma_build):** `dp6_with_a17.py ... -- seed_sweep.py --release dr4 --mode g-only --K 50 --cut13
  extract-builder --fit --ladder --allow-network --tag dr4_g50` with `--jobs 10` (DR4PAR1), then `seed_label.py
  --evaluate`. 12-02: about 1.6 h (G10 started 14:41 local, output 16:17 local); on DR3 7,333 s (builds 2.5 min, 101
  fits 8.8 min at 8 at a time, 1.7 h of serial ladder fits). `seed_sweep.py` hard-codes the live extract through the
  driver; it needs the same import-and-wrap. Its `--fit` produces gamma-hat, so with the seal only the builds may run
  before S8 (omit `--fit --ladder`), and the fits run in S8.
- **G11 NSS-off rung:** `dp6_with_a17.py ... -- dr4_push_2026_11_05/DP1_nss_off_rung/nss_off_rung.py --release dr4
  --manifest <M> --cut13 cones-literal --neighbours-manifest <NM> --missing-cones extract-fallback --allow-network
  --out-csv <OUT>/nss_off_rung_dr4.csv`, then `dp8_fallback_count.py`. 12-02: 7,909 pairs, 570 reaching cut 13 without
  a cone (extract fallback, as decision 11-15b Q2). Minutes; DR3 peak 4.25 GB. Build before S8 under the seal.
- **G11S seed-mean NSS-off entry:** `dp8_seed_mean_release.py --release dr4 --cut13 cones-literal --fit-path pipeline
  --K 50 --rung-missing-cones extract-fallback ...` through the DR4PAR1 prefill route; 12-02 wall 629 s, fit RSS 3.96
  GB, wrapper RSS 4.83 GB (`G11S_seed_mean.out`). It fits inline (`dp7_seed_mean.py --fit-path` is required), so it
  runs only in S8.
- **O12 sigma_sys:** `python3 -B dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py --base <PRIM> --nss-off
  <rung> --nss-off-seed-mean <SM> --seed-manifest <G50> --tag ... --out-json ...` (`dr4_release_day.sh:269`). Rungs
  R_chance < 0.001 and 3 <= s < 20 kAU are post-filters of the base CSV (`dp3_sigma_sys.py:77-78`); the NSS-off entry
  is the seed mean. Hard-coded: `make_population` with 25-250 pc (`:72`). Seconds plus three fits.
- **Estimate after unsealing:** about 2.5-3.5 h, dominated by G10's serial ladder fits; the same for 400 and 500 pc
  (fit cost depends little on N).

## 2. The seven questions

1. **Columns in bulk `gaia_source`.** `vosi_tables.xml` lists 123 columns for `gaiadr4.gaia_source`, including
   everything the builder and stage G read: the 16 extract columns (audited in the Parquet files by W1 B4; only
   `ipd_frac_multi_peak` is int32 instead of short, departure D1), `parallax_pmra_corr`, `parallax_pmdec_corr`
   (float), `ruwe`, `ipd_frac_multi_peak`, `radial_velocity`, `radial_velocity_error`, and VET1's `rv_nb_transits`,
   `rv_renormalised_gof`. The bulk Parquet schema of the correlation and VET1 columns was **not yet audited** (W1's B4
   covered 18 columns, M1's 9); a footer-only B4 run (about 215 MB) settles it. **Not in `gaia_source`:**
   `rv_chisq_pvalue` (only in `gaiadr4.all_source_rvs`, per VET1's note) and `astro_scanangle_sig35` (only in
   `gaiadr4.spurious_signal`). Both tables are in ESA's bulk repository (saved root listing
   `../_external_data/sb1_dr4_bulk/listing/root_catalogue_sizes.txt`: `spurious_signal` 182 GB, `All-source/
   all_source_rvs` 28 GB; ESA's documentation section 23.2.3, saved in `closure_2026_12_03/DR4EA1_.../fetched/`, says
   the repository holds every DR4 product except six epoch products). Reading two columns for scattered stars costs
   page reads: M1 needed 47 GB of data reads for 140,536 scattered `gaia_source` ids. Estimate for VET1 on the shell's
   candidate components plus a field sample: **10-40 GB**. Fetched from the archive on 12-02: the base extract (G3, logged
   in), the Sigma_18 counts, the stage-G correlations (sync), the 19 multiple-star id files (in-list), the VRUWE
   `all_source_astrometry.ruwe` (in-list), the DUP1 columns, the VET1 columns (`all_source_rvs`, `spurious_signal`,
   into `../_external_data/vet1/`), and TWV1's ipd fetch (running now). Read from bulk on 12-02: W1 (`GaiaSource/`),
   the cones (`All-source/AllSourceAstrometry` and `AllSourcePhotometry`), M1 (`Cross_match/Dr3Neighbourhood`,
   `GaiaSource`, `AllSourceAstrometry`).
2. **Chance-alignment scaling.** 12-02: 37.6 M chance pairs, 307 k candidates, 13,131 needed, 979 s on 4 processes.
   For 12-40 M base rows: chance pairs 0.2-1.1 billion (10-30x, pilot needed), so the DR4SF1 script as written cannot
   hold them (it stacks all 30 feature arrays: 22-62 GB at 7 x float64, twice). With the three changes of section 1.4:
   Ns 1-8 h, peak 8-15 GB per process. The only map is `sigma18_hpx7.fits`; it does not depend on the extract
   threshold and needs no rebuild. Sky-region chunking is not supported and not needed; chunk the training rows.
3. **Multiple-star ids.** 12-02: archive in-list on 45,944 superset ids, 19 tables (section 1.5). Shell: W2 from bulk,
   id columns of all 19 tables, filtered locally; 1-3 GB; checked against the 12-02 archive files.
4. **Cones.** 12-02: 16.7 units and 1.35 MB per pair (8,769 pairs, 11.85 GB, 308 s). Shell: about 6.8 / 5.5 units per
   pair; **5-12 GB (400), 7-16 GB (500)**, minutes.
5. **Cut 5.** The code (`build_catalog.py:312-314, 334`):
   ```
   d1, d2 = 1000 / p1, 1000 / p2
   sd = np.hypot(1000 * S["parallax_error"][a] / p1 ** 2, 1000 * S["parallax_error"][b] / p2 ** 2)
   "plx consistency": np.abs(d1 - d2) < np.minimum(4 * sd, 8),
   ```
   Model: each of the 7,416 pairs moved outward as `cs1_power.py` does; stated sigma_d from `sigma_plx(G, dr4=True)`;
   true scatter = f_true x stated; pass probability 2 Phi(min(4 sd, 8) / (f_true sd)) - 1. Script and output:
   `cs1cut5/cs1_power_cut5.py`, `.out`, `.json` in the scratch folder (copy into the lane if wanted). It reproduces
   cs1_power's 6,476 / 10,146 / 18,202 exactly.

   | shell (pc) | cs1_power N | cut 5 removes (table errors) | N corrected | removes (errors x 1.073, DR4NZ1 D2) | N corrected | median M_tot (cs1 / with cut 5) | pairs M_tot < 1.2535 (fraction) |
   |---|---|---|---|---|---|---|---|
   | 250-350 | 6,476 | 2.3 % | 6,328 | 3.0 % | 6,284 | 1.537 / 1.547 | 1,566 (0.25) |
   | 250-400 | 10,146 | 4.2 % | 9,722 | 5.2 % | 9,624 | 1.584 / 1.599 | 1,970 (0.20) |
   | 250-500 | 18,202 | 9.3 % | 16,509 | 10.9 % | 16,220 | 1.675 / 1.703 | 2,265 (0.14) |
   | 350-500 (info) | 11,726 | 13.2 % | 10,181 | 15.3 % | 9,936 | 1.745 / 1.782 | 699 (0.07) |
   | 250-700 (info) | 35,857 | 22.2 % | 27,883 | 24.6 % | 27,050 | 1.826 / 1.836 | 2,288 (0.08) |

   For reference the 250 pc catalogue: median 1.253, 3,708 pairs below 1.2535. The 8 pc limit binds (4 sd > 8 pc) for
   67 % / 79 % / 88 % of the shell weight in the three shells. The low-mass pairs barely grow past 400 pc (G < 17).
   Counts stay upper bounds (chance alignment, extinction, crowding, close-pair resolution not modelled). The model's
   vtilde-error term alone removes 8.6 % (400) and 12.3 % (500) of pairs; the real Monte Carlo cut removed 6 % at
   250 pc against 1.3 % modelled, so the real shell loss is likely larger.
6. **Sealing.** `v_perp_kms` is first computed inside `frozen_cuts` (`build_catalog.py:321-322`: `dpm`, `vsky`; placed
   in the table at `:358`). Its first call is the driver's candidate pre-cut (`dry_run_driver.py:263`). The registered
   cut 15 itself reads it (`dry_run_driver.py:294-296`: `vt0 = v_perp / vc0`), so it cannot be kept from the code,
   only from people. Least invasive: the wrapper calls `D.run(...)`, which returns the CSV **in memory** (the driver
   writes only with `--out-csv`); the wrapper splits it at once into (i) the catalogue without `v_perp_kms` and (ii) a
   sealed file of `source_id1, source_id2, v_perp_kms`, read-only mode, sha256 of both parts and of the full CSV
   printed. Apply the same split to every seed and rung build. Also kept from analysis until S8: `stage_F.npz`
   column 7 of `Xc` (a relative-proper-motion statistic of every candidate) and the stage-C/E files. `R_chance` and the
   error-cut flag stay in the catalogue as registered columns; they correlate weakly with the velocity, and the draft
   should say so. Of the builder's table columns (`build_catalog.py:358-360`) only `v_perp_kms` carries a velocity;
   CFG816's pair table (`make_pair_table.py`, columns `drv_kms`, `vt_err`) adds an RV difference, so it is made only
   after unsealing. Criteria section 7 also bars forming a pair velocity from the per-star proper motions in
   `stage_A.npz` and the chunks; the wrapper cannot enforce that, only the lane's rules can.
7. **Other processes and disk (checked with `ps` and `df`, nothing touched).** Running now: the archive cone fetch
   `q1_cones_dr4.py` (pid 48343, 4.4 h, writing `dr4_extract/dp3_q1/`), KZD1's archive fetches `kzd1_fetch.py` (pids
   9439 and 9521, logged in, writing `../_external_data/kzd1_dr3` and `kzd1_dr4`), and TWV1's `twv1_ipd_fetch.py`
   (pid 50407, archive). None uses the bulk repository now. Two long-lived `hermes` Python processes (pids 1083,
   1390) are not data jobs that could be identified. Free disk: **282 GiB** (1.8 TiB volume, 85 % used); RAM 64 GB;
   16 cores. 12-02 extracts: `real_research/data/widebinaries/dr4_extract/` 2.3 GB and `dr4_extract_bulk/` 3.3 GB;
   `../_external_data/` 29 GB. The shell goes in the new `dr4cs1_shell/` beside them (section 0).

## 3. Steps that cannot be done from bulk files (or are not confirmed)

- **DR3 proper motions** for the Q3 detector (shell candidates and a field sample of about 2 M stars). DR4's
  `Dr3Neighbourhood` gives the DR3 id but not DR3 motions. DR3's bulk `gaia_source` is compressed CSV (no column
  reads); a full download would be hundreds of GB (size not measured here). Archive id-list queries on
  `gaiadr3.gaia_source` are the practical route; the anonymous queue has refused jobs since release.
- **`astro_scanangle_sig35`** (`spurious_signal`) and **`rv_chisq_pvalue`** (`all_source_rvs`) for Q4: both products
  are in the bulk repository (saved root listing). No bulk reader for them exists yet (new code, M1-style id reads);
  the frozen criteria (section 6) report C2 as NOT BUILT if they cannot be obtained.
- **The archive spot-check** that decision 12-02c item 4 requires: the archive governs any difference. For stars inside
  286 pc, the 12-02 archive files give an offline check (extract chunks 00-02, correlations, NSS ids, VET1 columns).
  For shell stars beyond that, no archive comparison exists until the queue admits queries.

## 4. Totals

| | D_out = 400 pc | D_out = 500 pc |
|---|---|---|
| base extract threshold | parallax > 2.187 mas | parallax > 1.750 mas |
| base rows (estimate) | 12-20 M | 20-40 M |
| transfer: base extract | 125-150 GB | 140-160 GB |
| transfer: multiple-star ids (W2) | 1-5 GB | 1-5 GB |
| transfer: cones (W3) | 5-12 GB | 7-16 GB |
| transfer: VET1 columns (`spurious_signal`, `all_source_rvs`), candidates + field sample | 8-35 GB | 10-40 GB |
| **total transfer (bulk)** | **about 140-200 GB** | **about 160-220 GB** (cap 300 GB) |
| disk kept: extract, parts, correlations | 2.5-4 GB | 4-8 GB |
| disk kept: stage files A-F (E per realisation) | 6-15 GB | 12-35 GB |
| disk kept: cones, ids, A_V, catalogues | about 1 GB | about 1.5 GB |
| **total disk kept** | **about 10-20 GB** | **about 17-45 GB** (about 10-20 GB if stage E is deleted after F) |
| wall time to the sealed catalogue | about 5-12 h | about 8-20 h |
| wall time after unsealing (O9, G10, G11S, O12, O16) | about 2.5-3.5 h | about 2.5-3.5 h |
| DR3 proper motions (archive) | queue-limited, hours | queue-limited, hours |

The draft's 90-145 GB for the base extract is low for 500 pc (phase 2 nearly everywhere plus the correlations); its
30-80 GB for the cones is high (the cones shrink with distance). Its total of 130-240 GB brackets this estimate.

## 5. What needs the owner's approval beyond the GO line

Already settled by the frozen criteria (`DR4CS1_shell_250_500pc/FROZEN_CRITERIA.md`): the order of field calibration
after the fetch (item 6 of section 0, section 8); every fit, including the ladder rungs, only at S8 after unsealing
(section 8), so G10 and G11S run as builds only before S8; the handling of steps that cannot be built (section 6).

Still open:

1. **New compute routes, each a departure with a 12-02 equivalence gate:** stage E per realisation (bit-identical);
   Nc on needed rows only (bit-identical); the chance KDE summed over training chunks (**equal only to tolerance**, so
   a tolerance rule and the `R < 0.01` agreement test must be accepted); correlations from the bulk extract instead of
   the builder's archive query; W2 for the multiple-star ids; W1 extended with extra columns; new bulk readers for
   `spurious_signal` and `all_source_rvs`.
2. **The W1 cap.** W1 hard-codes 150 GB; the shell needs about 175 GB for that product alone. The GO line's 300 GB
   overall cap covers the total, but the per-product cap is a change to a copied script.
3. **DR3 proper motions.** The GO line names them but no bulk route exists in DR4 files (section 3). Archive id-list
   queries need access the queue grants; 12-02 used a logged-in session (DP9) as a departure; decision 11-15b T3 kept
   access anonymous. Without them, C2 is NOT BUILT (criteria section 6).
4. **Which archive spot-check stands for the shell** (decision 12-02c item 4): the offline comparison on stars inside
   286 pc against the 12-02 archive files, plus a later archive sample when the queue opens.
5. **The R statistic** (CFG825, once-only slot used on 12-02) is not in the criteria; confirm it is not scored.
6. **Row order.** Bulk rows come in source_id order, the archive's in none; stages E, F and G draw seeded numbers that
   depend on row order. On 12-02 this was accepted as Monte Carlo noise (W1 note N3); confirm for the shell.
7. **Disk.** Up to about 45 GB kept; DR4BLK1's floor of 100 GB free holds with 282 GiB free.

## 6. Not determined here

- The real base-row count and chance-pair growth (a pilot through stage A-D and one realisation of E settles both).
- Peak memory of 12-02 stages B-F (not logged).
- The sub-folder layout and file counts of `spurious_signal`, `all_source_rvs` and the 19 multiple-star products (only
  the root sizes are saved).
- The bulk Parquet types of the correlation and VET1 columns (footer audit needed).
- The size of a full DR3 bulk `gaia_source` download.
- The exact argv of the 12-02 G6 and G8 runs (reconstructed from the wrapper and the JSON records).
