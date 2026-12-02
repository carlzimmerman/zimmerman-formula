# DR4PAR1 E3: what each offline step reads and writes, and which may overlap

Read from the code at the commit of the criteria (e4f2f0ecdf). Paths: `EXT` = `real_research/data/widebinaries/dr4_extract`,
`OUT` = `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02`, `M` / `NM` / `C.csv` the manifest, neighbours manifest and candidates
in `OUT`. "Build" means a stage-G build (the driver's `run()`); "fit" means the frozen pipeline's own `--catalog` run as a subprocess.
kappa = 1/2 FITTED; footings never pooled. DR3 numbers are code-path tests, never results.

## 1. The one fact that decides most overlaps: the correlation caches

Every build calls `dry_run_driver.stage_g`, which fetches the parallax-proper-motion correlations of the post-cut stars. With
`--allow-network` (every DR4 build step):

* **k = 0 builds** (G6, G8, G10 build 0, G11, G11S builds of k = 0) use the frozen builder's `fetch_correlations` on
  `EXT/stage_G_corr_primary.npz`. If one id is missing it re-queries **all** ids and **overwrites the file** with only this build's
  ids (`build_catalog.py` lines 418-437; `np.savez`, not atomic).
* **k >= 1 builds** (G10, G11S) use `fetch_correlations_delta` on `EXT/seed_k<k>/stage_G_corr_primary.npz`, primed read-only from
  the k = 0 file; they query only missing ids and **always rewrite** the per-k file with `np.savez` (driver lines 105-122).
  `seed_sweep.py` (G10) and DP7 through DP8 (G11S) use the **same** per-k path (`corr_cache_path_k`).

The cache contents are archive values, so the order of builds cannot change a number; but two builds writing or reading the same
`.npz` at the same moment can read a half-written file. **Rule: no two steps' BUILD phases overlap on DR4.** Fits read only their
CSV and write nothing (the pipeline opens one file, the `--catalog` CSV, and prints to stdout), so fit phases may overlap anything.
Offline on DR3 the caches are read only (`offline_correlations` never writes), which is why the DR3 demonstration below can
overlap two sweeps.

## 2. Step by step

| step | reads | writes (path patterns) | caches | peak memory |
|---|---|---|---|---|
| G7 cone fetch | `C.csv`, `EXT/stage_A.npz`, `S` | `EXT/dp3_q1/*` (cone FITS, chunks), `OUT/manifest_q1_dr4_all.json`, `OUT/G7_q1_fetch.out` | none of the correlation caches | network-bound, small |
| G10 seed sweep (`seed_sweep.py`, under DP6) | `M` (A17 id files), `EXT/stage_A.npz`, `EXT/stage_F.npz`, `EXT/AV_sfd98.npz`, `EXT/stage_G_corr_primary.npz` (k = 0: read and possibly rewritten; k >= 1: prime, read-only) | `EXT/seed_sweep/seed_sweep_{planned,manifest}_dr4_g50.json`, `EXT/seed_sweep/seed_sweep_dr4_g50.out`, `EXT/seed_k<k>/final_dr4_g50.csv`, `EXT/seed_k<k>/ladder_{R_chance_0_001,sep_3_20_kAU,RUWE_1_2_both}.csv` (**untagged**: any other sweep on the same extract overwrites them), `OUT/G10_*.out`, `OUT/G10_a17.json` | builds: `EXT/stage_G_corr_primary.npz` (k = 0) and `EXT/seed_k<k>/stage_G_corr_primary.npz` (k >= 1), written | wrapper 1.6 GB (DR3); each fit 3.9 GB |
| O9 fit (+ amdt14, arm_c) | `OUT/wide_binaries_dr4.csv` | `OUT/pipeline_dr4.log`, `OUT/pipeline_dr4_fitlines.out`, `OUT/amdt14_dr4.out`, `OUT/arm_c_dr4.out` | none | 3.95 GB (runbook, DR3) |
| G11 NSS-off rung (`nss_off_rung.py`, under DP6; the wrapper does not pass `--fit`) | `M`, `NM` and the cone files, `EXT/stage_A.npz`, `EXT/stage_F.npz`, `EXT/AV_sfd98.npz` | `OUT/nss_off_rung_dr4.csv`, `.csv.manifest.json`, `OUT/G11_*.out/json`, `OUT/nss_off_status.txt` | k = 0 build: `EXT/stage_G_corr_primary.npz`, may be rewritten | 4.25 GB (runbook, DR3) |
| G11S seed-mean sweep (DP8 launcher -> DP7, under DP6) | as G11, k = 0..50 | `OUT/G11S_seed_mean/{dp7_dr4.json,dp7_dr4.out,dp7_dr4.dp8.json}`, `OUT/G11S_seed_mean/parts/dp7_dr4_k<NN>.json`, `OUT/G11S_seed_mean/work/k<NN>_cones-literal_pipeline/{base,rung}.csv`, `OUT/G11S_seed_mean/work/fit_cache.json`; reads `EXT/seed_k<k>/final_g50.csv` if present (K4; on DR4 the G10 file is named `final_dr4_g50.csv`, so K4 finds none) | builds: `EXT/stage_G_corr_primary.npz` (k = 0) and `EXT/seed_k<k>/stage_G_corr_primary.npz`, written: **the same files as G10** | wrapper 3.4 GB (DR3), 4-5 GB stated for DR4; each fit 4.0 GB |
| O12 sigma_sys | `OUT/wide_binaries_dr4.csv`, `OUT/nss_off_rung_dr4.csv`, `OUT/G11S_seed_mean/dp7_dr4.json`, `OUT/seed_sweep_manifest_dr4_g50.json` | `OUT/sigma_sys_dr4.{json,out}`, `OUT/stage_A_nss0.npz`, `OUT/pairs_dr4.csv`, `OUT/O12_*.out` | none | about 1 GB (runbook) |
| O12r (information) | as O12 + `EXT/stage_A.npz` | `OUT/sigma_sys_dr4_ruwe_info.{json,out}` | none | about 1 GB |
| O16 sepbins | `OUT/wide_binaries_dr4.csv` | `OUT/sepbins_dr4.{json,out}`, `OUT/O16_sepbins.out`, `OUT/sepbins_status.txt` | none | about 1 GB |

`dp3_sigma_sys.py` writes `<out-json>` and its `.out` beside it; O12 and O12r use different names, so they may run side by side.

## 3. Which may overlap

| pair | may overlap? | why |
|---|---|---|
| G10 (all of it) with G7 (cone fetch) | **yes**, if the owner accepts archive queries from both at once | G10 reads nothing G7, G8 or later writes (inputs: `M`, stages A/F, AV, the k = 0 correlation cache written at G6). G7 writes only `EXT/dp3_q1/` and its manifest. No common file. (G10's delta fetches are archive queries under `GO G10`, beside the cone fetch's.) The claim in the criteria holds. |
| G10 builds with G8, G11 or G11S builds | **no** | all of them write `EXT/stage_G_corr_primary.npz` (k = 0, rewritten whole when an id is missing); G10 and G11S also write the same `EXT/seed_k<k>/stage_G_corr_primary.npz`. |
| G10 fits / ladder fits with anything | **yes** | they read `EXT/seed_k<k>/final_dr4_g50.csv` and the `ladder_*.csv` files that only G10 writes, and write nothing. |
| two seed sweeps on the same extract | **no** | the `ladder_*.csv` names carry no tag. |
| O9 with G10 fits, G11, G11S, O16 | **yes** | reads the finished primary CSV only; writes only its own `OUT/*dr4*` names. |
| G11 with G11S | **no** (G11S's DR4 run is gated on G11 anyway) | both build k = 0 on the primary cache. |
| G11S prefill (route P2) with the G11S run | **no** | same CSV paths under `G11S_seed_mean/work/`; the real run must start after the prefill exits. |
| G11S fits (prefill pool) with G10 fits and O9 | **yes** | fits write nothing. |
| O12 / O12r with G10, G11S | **no** | O12 reads their finished outputs. O12 with O12r: yes (separate outputs). |
| O16 with O9 / O12 | technically yes (reads only the primary CSV) | decision 2026-11-15b Q8 places it after the label steps; it is a minute, so it is left there. |

## 4. DR3 demonstration of an overlap

See `par1_e1.out` and `par1_e2.out`: the P1 seed sweep (G10 form) was in its serial ladder phase while the whole P2 route (the G11S
prefill and the unmodified G11S pass) ran beside it; both outputs equal their committed serial references leaf for leaf. Offline on
DR3 neither writes a correlation cache, and they share no output path (G10: `dr3_extract/seed_k<k>/{final_par1_g50,ladder_*}.csv`,
`dr3_extract/seed_sweep/*par1_g50*`; G11S: the scratch out-dir only; DP7's K4 reads `seed_k<k>/final_g50.csv`, which nothing writes).
