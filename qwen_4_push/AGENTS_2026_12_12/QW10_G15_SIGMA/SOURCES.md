# SOURCES — QW10_G15_SIGMA

Every file read, its commit pin (`git log -1 --format=%h -- <path>` at the time of the run) and what
it supplied. Read-only throughout; nothing outside this lane was written. `sha256` prefixes are the
first 16 hex digits of the file at the run.

## A. The audit object (numbers entering the word)

| file | pin | sha256-16 | supplied |
|---|---|---|---|
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` | `8dd8f50f84` | `fcf81c89b0378d97` | the ladder object: `b 0.04124999999999912 / 0.02999999999999936`, `spread 0.0825 / 0.06`, `base_gamma`, `base_sigma_fit`, the three shifts, `seed_mean_entry`, `Delta_bar`, `b_single_seed`, `a`, `e`, `g2`, `sigma_build` |
| `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py` | `7b3d933e3f` | `f5df0243fa7d4b56` | the frozen rule `sigma_b_from_ladder = max(0.020, ½ spread)`, `SYS_A = 0.020`, `k = 3`, anchors, gate, guard; run unchanged in C3/C4 |
| `dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py` | `cdd71a3246` | `5fc753c0e24d502b` | the ladder recipe: `(b) = max(0.020, ½ full spread of {base, rungs, NSS-off})`, the rung definitions, the seed-mean wiring, the `(e)` jackknife and `(g2)` formulas |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log` | `f099fe2f8c` | `4ff43eba1e320515` | the registered fit `1.1375 ± 0.0475` / `1.1575 ± 0.0487`, `N = 7416`, bins/kappa |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/O12r.out` | `8dd8f50f84` | `124f8aeab7a9e92f` | the stage-a information call: `V6` RUWE rung, its shifts, and the V6-included spreads `0.1150 → 0.1025` / `0.0925 → 0.0675` (quoted 4-dp, D4) |
| `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` §1.5 | `a553a4a663` | `20677265fdace8e1` | the floor's source: `sigma_sys = 0.02` (frozen allowance), eccentricity-model mismatch `±0.015`, a0-footing spread `≤0.005`, residual shape/g_ext; `sigma_tot = sqrt(sigma_fit² + 0.02²)` |
| `prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md` | `3d82af0a7e` | `e25be2cf54bdd933` | A2/A3: definition table `(a)`–`(g3)`, `(f)` itemised quadrature `ecc 0.015, footing 0.005, shape 0.0373`, `(d) = 0.174`, owner ruling `(b)` primary, `(a)/(e)/(g2)` robustness |
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | `2a18b570e8` | `7c884e0e0a4cb9cb` | the estimator: per-bin medians, `Δχ² ≤ 1` fit interval (`sigma_fit`), 3e6 master, `N = 7416` |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G15_DR4_LANDING/REPORT.md` | `1d81ca21df` | — | G15's filed cell and the PASS arithmetic: `gamma_hat 1.1375/1.1575`, `sigma_fit 0.0475/0.0487`, `sigma_b 0.062911/0.057199`, `z_A +0.380/+0.598`, `max z_A at any N 1.195/1.710`, targets `0.007966667/0.0114` |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G15_DR4_LANDING/FROZEN_CRITERIA.md` | `f3ca248a31` | — | QW9's frozen reading of the label and its target definition |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | `c0e888f2fb0a6a6c` | G15's row: label table, anchors, `k`, `sigma_b` targets, `8.1e-6` Newton-side number |
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `e2ea58155d` | `be91a6b44a6c9441` | G15's sheet row `CANNOT BE DECIDED WITH DATA IN HAND`, `sigma_b 0.0629/0.0572` |

## B. The record's budget provenance and cross-checks

| file | pin | supplied |
|---|---|---|
| `dr4_push_2026_11_05/DP7_seed_mean_check/dp7_grade.json` | `dc617e142b` | the seed-mean entry: `Delta_bar` and its SE, the single-seed vs seed-mean reduction of `(b)`, the K=50 paired sweep |
| `doors_push_2026_10_22/D2_wide_binary_fork/d2_sigma_sys_defs.py` | `51030bbb6c` | the D2 recipe that `dp3_sigma_sys.py` ports: `(b) = max(0.02, ½ spread)`, the alternative definitions |
| `doors_push_2026_10_22/D2_wide_binary_fork/README.md` | `c27b941b99` | the definition table and the note that A71's σ_sys/√7 was an error; the inter-group spread 0.174 |
| `campaign_fresh_gravity/CFG943_dr4_readiness/README.md` | `7356bb671d` | mock calibration: the separation rung's `1σ_fit` pass fraction (`0.61 / 0.52`), i.e. rung shifts of ~`σ_fit` occur under a correct model; quoted as context, not used to reduce `(b)` |
| `campaign_fresh_gravity/CFG943_dr4_readiness/cfg943_mock_dryrun.out` | `7356bb671d` | `sep rung ok 0.61 / 0.52`; `gamma-hat canonical mean 1.0037 rms 0.0168 sigma_fit 0.0141` |

## C. Sibling lanes read for attribution (read-only, no edits)

| file | pin | supplied |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW6_DR4_COMPANION/REPORT.md` | `ed1670c1bf` | the companion-side attack on the same floor: `NOT BREAKABLE`, the `R_chance` rung as blocker, the re-fit spread `0.0800`/`(b) 0.0400`, the V2 master-size discrepancy `1.1675` vs `1.1850`, pairs `263,635/135,337` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_DR4_COMPANION/FROZEN_CRITERIA.md` | `0ed5993037` | QW6's frozen protocol and its own control/twin structure (not re-run here) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_DR4_KERNEL/REPORT.md` | `383a56ef99` | the kernel attribution: a kernel enters the label only through the anchor and the fit; `sigma_sys(b)` is not a kernel quantity and the six kernel cells all carry the filed `(b)` |

## D. House rules and context

| file | pin | supplied |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | standing house rules: criteria first, pathspec commits, twins fail on content, no network, footings never pooled, termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | the wave's termination line and frozen-criteria-first rule |
| `qwen_4_push/AGENTS_2026_12_12/QW10_G15_SIGMA/FROZEN_CRITERIA.md` | `0175e8b9d5` | this lane's frozen question, audit tests, word rule, controls and twins |

## E. Not read, not run (stated boundaries)

- **The 7,416-pair catalogue was not opened and the pipeline was not re-run** in this lane (D1).
  The registered fit is taken from `pipeline_dr4.log`, whose reproduction on the stored catalogue is
  QW9's C2 and QW6's A1 (`0.00e+00`).
- **No D15 object exists** on the record; none was created or simulated.
- **No Lean** is used: this lane states no theorem and proves no inequality; every claim is exact
  arithmetic on committed floats or a quoted record sentence.
- `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md` and
  `RELEASE_DAY_RUNBOOK_DR4.md` were located but not needed for the audit; the numbers used are in the
  JSON and log above.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
