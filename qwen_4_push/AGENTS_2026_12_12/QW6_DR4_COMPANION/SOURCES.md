# QW6_DR4_COMPANION · SOURCES (every record file read, with its commit pin)

Pins are `git log -1 --format=%h -- <path>` at the time of the run (2026-12-12, branch main). Paths are
repo-relative. "read in full" means the whole file was read in this lane; "quoted lines" means only the named
lines/sections entered a number or a sentence here. No file outside this list was read.

## Wave and closure context

| file | pin | how |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | read in full (house style, commit discipline, deliverables) |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` | `3598aa54e3` | read in full (§3 G2, §10 the 13/17 ceiling) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/FROZEN_CRITERIA.md` | `50a1d683d5` | read in full (G2 anatomy, G15 line, retirement rule, 3 sigma_b arithmetic) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/REPORT.md` | `50a1d683d5` | read in full (§2.3 band vs sigma_sys, §2.4 the required sigma_b) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G8_SHAPE/REPORT.md` | `bb8b6a9ab7` | quoted lines (the G2 no-PASS-route conclusion, via FINAL_CLOSURE §10) |

## The stored DR4 material (release lane)

| file | pin | how |
|---|---|---|
| `dr4_push_2026_11_05/DP2_n_forecast_triples/FROZEN_CRITERIA.md` | `583697a4f7` | read in full (line 61 = the frozen law-first / screened edge protocol) |
| `dr4_push_2026_11_05/DP2_n_forecast_triples/README.md` | `583697a4f7` | read in full (the triple-response table and the K=300 extension) |
| `dr4_push_2026_11_05/DP2_n_forecast_triples/dp2_triples.out` | `583697a4f7` | read (K=30 table, both footings) |
| `dr4_push_2026_11_05/DP2_n_forecast_triples/dp2_triples_K300.out` | `583697a4f7` | read (K=300 table, both footings — the frozen response function of §3.5) |
| `dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md` | `135c4ed74d` | quoted lines (the frozen sigma_sys recipe, D6/D7) |
| `dr4_push_2026_11_05/DP3_release_day/RELEASE_DAY_RUNBOOK_DR4.md` | `135c4ed74d` | quoted lines (step O9/O12 invocation) |
| `dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh` | `135c4ed74d` | quoted lines (the exact `--catalog` commands, lines 223-277) |
| `dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py` | `135c4ed74d` | read in full (the (b) definition and the seed-mean entry) |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` | `135c4ed74d` | the registered 7,416-pair catalogue, sha256 `43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3` |
| `…/release_2026_12_02/pairs_dr4.csv` | `135c4ed74d` | the pair-table form, sha256 `ee5e2920fef0da6e615577606f431d2ef6598cee3df36dcc22115721dce53558`; used for the column check (D1) |
| `…/release_2026_12_02/nss_off_rung_dr4.csv` | `135c4ed74d` | the NSS-off probe (7,909 pairs, s < 30 kAU) |
| `…/release_2026_12_02/stage_A_nss0.npz` | `135c4ed74d` | sha256 `2bc0ea726dd7da275c4eecc3091913e7496abf46cf4f72815e7babf64c916e4e`; the RUWE join (`source_id`, `ruwe`) |
| `…/release_2026_12_02/sigma_sys_dr4.json` / `.out` | `135c4ed74d` | read in full (the ladder fits, the shifts, `(b)` = 0.04125 / 0.0300, the seed-mean entry) |
| `…/release_2026_12_02/outcome_map_dr4.out` / `.json` | `135c4ed74d` | read in full (the registered label, the law-first edges 0.9727 / 1.0201) |
| `…/release_2026_12_02/pipeline_dr4.log` | `135c4ed74d` | the two registered fit lines (1.1375±0.0475 / 1.1575±0.0487) and the master-MC line |
| `…/release_2026_12_02/pipeline_dr4_fitlines.out` | `135c4ed74d` | quoted lines (the `[7(e)]` distances) |
| `…/release_2026_12_02/seed_sweep_manifest_dr4_g50.json` | `135c4ed74d` | quoted (sigma_build 0.0096 / 0.0090, used inside (g2) only) |
| `…/release_2026_12_02/O12_pair_table.out` | `135c4ed74d` | quoted (the pair-table summary: 7,416 pairs, RUWE ≥ 1.25 fraction 0.00998) |
| `dr4_push_2026_11_05/DP4_parallel_q1/FROZEN_CRITERIA.md`, `README.md` | `6e501581ae` | quoted (the parallel route; no number of theirs enters a tier) |
| `dr4_push_2026_11_05/DP5_dr4_fetchers/README.md` | `39a3dca02b` | quoted (fetch route only; no number enters a tier) |

## The multiplicity work already on record

| file | pin | how |
|---|---|---|
| `closure_2026_12_02/TWV1_hidden_triple_veto_variant/RESULT.md` | `e7fe713768` | read in full (V1 the 19-table union, R1 RUWE<1.15, R2, I2 the IPD cut and its removed-pair reading) |
| `closure_2026_12_02/TWV1_hidden_triple_veto_variant/FROZEN_CRITERIA.md` | `e7fe713768` | quoted lines (the veto definitions and the 2 sigma_fit word line) |
| `…/results/a1_R1.csv.fit.json` | `e7fe713768` | the record's own pipeline fit of the RUWE<1.15 subset: 1.1300±0.0475 / 1.1375±0.0450, N 7,193 |
| `…/results/a1_R2.csv.fit.json` | `e7fe713768` | R1+V1: 1.1375±0.0475 / 1.1450±0.0450, N 6,984 |
| `closure_2026_12_08/DLC1_devine_catalogue_like_for_like/RESULT.md` | `93f6d0f9d7` | read in full (his Tier 1 inside our domain = 1.1700±0.0500 / 1.1625±0.0525, 4,132 pairs) |
| `closure_2026_12_08/DLC3_devine_low_latitude_pairs/RESULT.md` | `166eee3ef9` | read in full (low-|b| pairs; L3 1.0900±0.0275) |
| `closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md` | `67a716149b` | read in full (the 250-500 pc shell: 1.0525±0.0365 / 1.0450, sigma_sys(b) 0.0200 / 0.0279, N 13,111) |
| `closure_2026_12_03/DR4VAR1_registered_reported_variants/RESULT.md` | `0d279a6c35` | quoted (V-RUWE: 7,454 pairs, 1.1075±0.0425 / 1.1150±0.0412) |
| `closure_2026_12_02/DR4RES1_results_deposit/ledger/LEDGER_DR4RES1.md` | `1bcfe21c85` | quoted lines (the registered sigma chain and sigma_sys(b) 0.04124999999999912) |

## The registered rule and the estimator

| file | pin | how |
|---|---|---|
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `bb899ecca3` | read §2 in full (the G15 line, D15, the sigma_b requirement table) |
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | `2a18b570e8` | read the estimator in full (`bin_medians`, `model_medians`, `fit_gamma`, `run_fit`, `ingest_csv`, `main`); sha256 `7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9`; imported/launched read-only |
| `campaign_fresh_gravity/CFG943_dr4_readiness/cfg943_model_medians.npz` | `7356bb671d` | sha256 `497992dbf53f69cb2d7b5de92fafc234ee2a1c0e6145bfaf0a08a1893c84d6a4`; quoted (the frozen 3,000,000-pair model; this lane reads its shape and grid only — the tier fits use the pipeline's own in-process master) |

External anchors (numbers from published abstracts, treated as data; not files on disk): Devine 2026 (Zenodo
24904469) Tier 0 N = 33,548, f_triple 18.2 ± 0.7 %, alpha_grav +0.367 ± 0.055; Tier 1 N = 17,229, f_triple 5.0 ± 0.4 %,
alpha_grav +0.076 ± 0.055; Tier 3 N = 4,881, +0.128 ± 0.100; Tier 4 N = 755, +0.037 ± 0.289.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
