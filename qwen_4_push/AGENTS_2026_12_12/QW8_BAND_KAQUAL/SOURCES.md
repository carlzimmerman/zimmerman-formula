# QW8_BAND_KAQUAL — SOURCES

Every record file this lane read, with its last commit pin and what was taken from it. Nothing outside
this folder was written; every file below was read-only. Paths are repo-relative.

## 1 · House rules and prior lanes

| file | commit | taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, word list, commit discipline, termination line |
| `qwen_4_push/AGENTS_2026_12_11/WAVE_STATUS.md` | (board) | wave conventions; read for context only (no `WAVE5.md` exists in the repo — checked, absent) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/REPORT.md` | `256539a056` | the kernel attribution (K-AQUAL vs K-ROUTEA), its §8 step 1 (this lane's object), the third-kernel `yE` defect (D4), the `b_par/b_perp` comparison quoted in D9 |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/FROZEN_CRITERIA.md` | `9f02e293a2` | the frozen-criteria format and the FROZEN_ASYMPTOTE provenance |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/QW8_KERNEL_ATTR_results.json` | `a24efe8e8a` | `kernel_fork.*.aqual` = `1.177377079762465 / 1.2128001984655021` (the frozen asymptotes) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_EFE_ASYMPTOTE/QW8_EFE_ASYMPTOTE_results.json` | `fbd29c550a` | the same two asymptotes and the wave-footing `a0` they were computed at |
| `qwen_4_push/AGENTS_2026_12_12/QW8_G2_SCREEN/REPORT.md` | (sibling, concurrent) | read only to confirm no overlap: that lane grades screens, this lane rebuilds the band; no number taken |

## 2 · The band's provenance (PRX1 §3) and the DR4 machinery

| file | commit | taken |
|---|---|---|
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | §3: "G2's line is Arm A's band, the law's own forecast (anchor 1.1614 / 1.1917)"; §2's G15 statistics (7,416 pairs, `sigma_fit`, `sigma_sys(b)`), used only to identify the sample, never to build the band |
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | `2a18b570e8` | `A0_CAN 9.36e-11` / `A0_ALT 1.13e-10` / `GEXT_PHYS = 1.9*A0_CAN` (L90-92); `GAMMA_TARGET…_ALT_TOP` `1.1614/1.1814/1.1917/1.2267` (L109-114); `y_newt_from_obs` / `y_extN` (the a0-line inversion `1.464688`, held fixed as `yE`); `gamma_of_y`; `make_population`; `bin_medians` / `model_medians` / `fit_gamma` / `EDGES` / `VTCAP / MINBIN / GRID`; `ingest_csv` (imported read-only, never modified) |
| `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py` | `cfadb658c0` | the whole band construction: PART A kernel/inversion/tensor, PART B Picard + QUMOND solver and V2/V3/V4 gates, PART C2 two-body benchmark (`deep_factors`, `exact_two_body`, `F_TM` rows), PART D `make_population_oriented` + injection + composition grades, PART E band/verdict; the base seeds `4242/4243` and battery `4242/1111/2222/3333/5555/7777`; `N_PRE 140000 / keep 30000 / master 400000`; the docstring's printed `f_tm ~ 1.4-1.7` (control C12) |
| `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` | `a553a4a663` | Amendment 8(a) (the kernel change), Amendment 10(a)/(d) (band anchors, `B_par 1.4732 / B_perp 1.2598 / L0 0.3674`) — read for provenance, not re-derived |
| `closure_2026_11_06/QX4_udg/aqual.py` | `beabff85b5` | line 1 and `mu_fn`: `mu(x) = x/(1+x)`, the record's exact static field |
| `closure_2026_11_06/QX8_sparc_exact_field/README.md` | `3ba7c78ce6` | "AQUAL with `mu = x/(1+x)`" — the kernel named as the action's exact static field |
| `closure_2026_11_06/EQUATIONS_IN_ORDER.md` | `d71ed082de` | steps 2.3 / 2.5 / 4.1 (`1 + J_Y = u/(1+u)`; `mu(g/a0) g = g_N ⇔ g^2 = g_N(g+a0)`) |
| `deepseek_push/DS_FINAL_2026_10_21/A25_kernel_conflict/report.md` | `38f3f83b77` | the record's own kernel determination (CLOSED-DERIVED, Langmuir/simple) |
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/cq2.py` | `95303af61c` | the adopted theory's Newton-side reading (form B: `gamma_v − 1 = 8.1e-6` at 20 kAU) — context only; this lane grades no data |

## 3 · The pair-sample statistics (the measured catalogue)

| file | commit / hash | taken |
|---|---|---|
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pairs_dr4.csv` | git `8dd8f50f84`; sha256 `ee5e2920fef0da6e615577606f431d2ef6598cee3df36dcc22115721dce53558` (manifest) | 7,416 pairs; columns `sep_kAU, v_perp_kms, M1, M2, d_pc` consumed by `ingest_csv` for control C10. **The band does not consume the measured pairs** — it is a forecast object |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pairs_dr4.csv.manifest.json` | (in the same commit) | `n_pairs 7416`, `min_sep 2.0000 kAU`, `max_sep 29.8835 kAU`, `max_d 249.98 pc` — the frozen cuts the population model emulates |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log` | `f099fe2f8c` | the record's measured fits `1.1375 ± 0.0475` (6 bins) / `1.1575 ± 0.0487` (7 bins) used as C10's reference; the pipeline seed `20261216` (D3) |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md` | `f1e9d9db8d` | the release record's `gamma-hat` summary and the 7,416-pair catalogue identity |

## 4 · Read but not used for any number

- `qwen_4_push/AGENTS_2026_12_12/QW8_EFE_ASYMPTOTE/FROZEN_CRITERIA.md` (§2 wave footings) — the `a0` values
  behind the frozen asymptotes; the pipeline's own rounded `9.36e-11 / 1.13e-10` are used for the band, and
  the difference on the alt footing (`1.212591` vs `1.212800`) is printed, not hidden.
- `prep_2026/gaia_dr4_prep/wide_binary_pipeline.out`, `amendment2_derived_efe.out`,
  `amendment3_systematics.out` — context on the pipeline's own runs; no number taken.
- `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` — the G2 row's word, read to confirm this lane
  changes nothing on the sheet; no number taken.
- `README.md` §1 (the `Delta chi^2 = 158.0 / 75.3` kernel exclusion) — quoted as context in the criteria's
  kernel description, not used as a number.

## 5 · What is NOT in the repository, and is therefore not claimed

- No K-AQUAL band of any kind existed before this lane (`QW8_KERNEL_ATTR` §1, verified by search over
  `1.1614/1.1814/1.1917/1.2267`); this lane's floor is the first K-AQUAL band number on the record.
- No captured output of `aqual_efe_full_solve_2026.py` is committed (no `aqual_efe_full_solve_2026.out` in
  the tree). The route-A control therefore re-derives the four anchors from the script itself, which is
  stronger than quoting a capture: it reproduces them to `1.6e-15`.
- No `WAVE5.md` exists under `qwen_4_push/AGENTS_2026_12_11/` (the brief refers to one); `WAVE_STATUS.md` is
  the file present and was read instead.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
