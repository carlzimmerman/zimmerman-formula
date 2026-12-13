# QW5_G0B_SURFACE — SOURCES

Every read-only file this lane used, with the commit that pins its content. Nothing in any
of these folders was edited. The lane's own criteria commit is `aa99972ee2`
(FROZEN_CRITERIA.md, alone, before any script or number existed).

## Wave documents

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (shared brief) | `393f0a9049` |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `28a211c376` |
| `qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md` | `4517c75aa0` |
| `astra_63_push/WAVE4_CLOSE.md` (item 1, the named blocker) | `a1c1173e52` |
| `astra_63_push/CLOSURE.md` (steps 3-5) | `6d19b7f2a9` |

## Record lanes (read-only; never edited)

| lane / file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/FROZEN_CRITERIA.md` (S1/S2/S3, P1-P9, verdict rule) | `394e65db34` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/REPORT.md` (D_3 at the record surface; open step 1) | `457d703426` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md` (D1-D12) | `1e7deab602` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/QW5_G0B_POST_results.json` (P1b control numbers) | `1e7deab602` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/FROZEN_CRITERIA.md` | `c6fb782dd6` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/REPORT.md` (fold caustic; `J_min -> 0`; open step 1) | `f63dc6b0f7` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_cont_core.py` (engine, fold audit) | `f63dc6b0f7` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md` | `15d0440683` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md` (frozen `D_3`, identity, K7/K8) | `cadf1c7f78` |

## Device and data (read-only)

| file | commit |
|---|---|
| `fable52_push/FLD1_fold_reach/fld1_shells.py` (the 2400-shell device) | `0d9227c7d5` |
| `fable52_push/COL1_clock_collapse/col1_lib.py` (`law_g`, `G`, `a0_of`, units) | `899241a0f8` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py` (text insertions, `mph`) | `c7b3195af1` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_{canonical,alt}_M{9,10.45,11.5}_N2400_A11.3.json` (stored S-cos series; no 10.75 exists) | `031674b8b5` |
| `closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json` (footing settings, `nbar0`) | `c4008a456c` |
| `deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.json` (`Phi_3/c^2` column) | `fe264016b0` |

## The lane's own files (written here only)

- `FROZEN_CRITERIA.md` — `aa99972ee2`, alone first.
- `qw5_surf_lib.py`, `qw5_surf_engine.py`, `qw5_surf_run.sh`, `qw5_surf_analyze.py`,
  `qw5_surf_twins.py`, `twins/`, `twins/controls/`, their `.out` captures,
  `QW5_G0B_SURFACE_results.json`, `REPORT.md`, `DEPARTURES.md`, this file — the result
  commit (see the report footer).
- `_scratch/` — the 14 run JSONs and per-run logs, untracked by design.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
