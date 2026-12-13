# QW5_G0B_POST — SOURCES (every record file read, with its commit pin)

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST`. All files below are READ-ONLY here;
nothing in them is edited by this lane. Pins are `git log -1` on the path at the time of
the run (2026-12-12), plus the lane's own commits.

| file | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (shared brief) | `393f0a9049` |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` (wave dispatch) | `6dfecff195` |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` (board) | `f284d81e42` |
| `qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md` | `4517c75aa0` (codex `a1c1173e52`) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md` | `54ff043459` (its section-3 numbers taken at `cadf1c7f78`) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md` | `54ff043459` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/g0bf_identity.py` (C1/C2 witness constructions) | `54ff043459` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/g0bf_cosmo.py` (K4 estimator, bench interpolation) | `54ff043459` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/QW4_G0B_FLUX_results.json` | `54ff043459` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/REPORT.md` | `e87a0c700f` (result `f63dc6b0f7`) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/FROZEN_CRITERIA.md` | `c6fb782dd6` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_cont_core.py` (multi-stream + pressure engines) | `f63dc6b0f7` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_continuations.py` (T2(i)/T2(ii) numbers) | `f63dc6b0f7` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/FROZEN_CRITERIA.md` | `c7b3195af1` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/AMENDMENT_A2.md` (A = 11.3 tuning) | `c7b3195af1` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py` (the device's insertions) | `c7b3195af1` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/run_csd1.sh` | `c7b3195af1` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_{canonical,alt}_M{9,10.45,11.5}_N2400_A11.3.json` (the six S-cos histories and the read-only R_3(t) surfaces) | `031674b8b5` |
| `fable52_push/FLD1_fold_reach/fld1_shells.py` (the 2400-shell device) | `0d9227c7d5` (2026-11-10, before the CSD1 runs) |
| `fable52_push/COL1_clock_collapse/col1_lib.py` (units, Cosmo, law) | `899241a0f8` |
| `closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json` (footing settings) | `c4008a456c` |
| `deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.json` (Phi_3/c^2 column) | `fe264016b0` |
| `astra_63_push/CLOSURE.md` (step 5) | `6d19b7f2a9` |
| `astra_63_push/WAVE4_CLOSE.md` (item 1) | `a1c1173e52` |

Lane-local pins: `FROZEN_CRITERIA.md` committed ALONE first at `394e65db34` (1 file, before
any script, run or number); the result commit is `1e7deab602` (19 files: this file, REPORT,
DEPARTURES, the five scripts, the runner, the three `.out` captures, the results JSON and
the six twins/controls).

No other folder was read. R6CONV enters only through its committed `phi_over_c2` column
(P9), and no R6CONV script was run.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
