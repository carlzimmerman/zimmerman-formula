# QW7D_G0B_PHASE — sources (every record file read, with its commit pin)

Read-only. Commit pins are `git log -1 --format=%h -- <path>` at the lane's run time; a
pin of a multi-file commit names the commit that last touched that path. Nothing in this
list was edited. Files read but carrying no number used here are marked so.

## Wave

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | the lane rules, footings, words, commit discipline |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | wave-5 rules and the 2026-12-12 termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `ffefc7c0f1` | the QW5_G0B_PHASE row and the named G0b open item |
| `qwen_4_push/AGENTS_2026_12_12/IMPOSSIBILITY_SCOPE_2026_12_13.md` | `dec952018b` | the record's own sentence "G0b — row-inconsistent, not theory-impossible" and the 1.657726/1.829908 pair |

## The G0b row as registered

| file | pin | what was taken |
|---|---|---|
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `e2ea58155d` | row G0 (via G0b): FAILS/FAILS, "the clock's own flow gives 1-7 % (2-12 % seeded) of rule 6's charge" |
| `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` | `5d43415f65` | the same row in the frozen snapshot |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | section 8: "G0b stays FAILS until a lane with criteria frozen first derives rule 6's charge from the action's own clock flow"; no data row |
| `qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/package.json` | `46fd186036` | the roster requirement string used verbatim: "D_3 >= 1 on both footings and A5 = 5.41/(C_law/M_b) >= 1" |

## The numbers G0b's clauses name

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md` | `cadf1c7f78` | the frozen benchmark `D_3 = 0.08570 / 0.07770`, `C_law/M_b = 8.9683 / 9.8998`, the shortfalls 11.669x / 12.870x and the charitable 4.630x / 5.837x |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/QW4_G0B_FLUX_results.json` | `cadf1c7f78` | `K5_bench`: `D3` and `C_over_Mb` per footing at `log10 M_b = 10.75, z = 0.3`, and the `z = 0 / 2.2` cells — the source of statistic S1, read not recomputed |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md` | `15d0440683` | the benchmark's construction (bilinear in `log10 M_b` and `z`) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/QW5_FORMATION_NORM_results.json` | `2bda0187b7` | `A5 = 0.6032358417983342` canonical / `0.5464756863775025` alt, both `below_one: true` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md` | `2bda0187b7` | A5's statement and the "formation-set / conserved" clause separation |
| `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md` | `a889e7715b` | `Q_req = 3.558300 / 4.489800 M_b` (charitable), the `5.41/8.9683` ceiling, `P_EX`/`P_DON`, the donor debit and the released energy |
| `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/QW5_ACTION_TERM_results.json` | `a889e7715b` | the same `Q_req` row used by gate G5 |

## The surface and the statistic this lane builds on

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_SURFACE/REPORT.md` | `7c7dc42cc4` | the derived fold surface (single oscillating caustic shell), the single-phase values `0.09353 / 0.00419`, the phase range `0.00446-1.03431 / 0.00402-0.90857` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_SURFACE/FROZEN_CRITERIA.md` | `aa99972ee2` | the fold-surface definition restated verbatim in this lane's criteria section 3 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_SURFACE/QW5_G0B_SURFACE_results.json` | `7c7dc42cc4` | the committed single-phase `D` at `z = 0.3` used by control C2 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/REPORT.md` | `1962338638` | `D_bar = 0.025495 / 0.023443`, FAIL 39.2x / 42.7x, the four uncertainty components, the open steps |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/FROZEN_CRITERIA.md` | `4fd218f7f0` | window `z in [0.20, 0.55]`, the level-crossing cycle rule, complete-cycle trimming, trapezoid quadrature, `n_c >= 5` — inherited verbatim as this lane's estimator |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/QW5_G0B_PHASE_results.json` | `156e40edbf` | `D_bar`, `C_over_Mb_cyclemean = 1.050819334587166 / 1.2085647117348741`, `D_single_phase_bench`, `n_c`, the per-cycle values — the control reference for G2/C3 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/qw5_ph_engine.py` | `156e40edbf` | copied verbatim as `scripts/qw7d_engine.py`; the five mechanical substitutions are listed in that file's header |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/qw5_ph_lib.py` | `156e40edbf` | copied verbatim as `scripts/qw7d_lib.py` (surface extractor, `mph`, `q_of`, `trapz_mean`, `estimate`) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/qw5_ph_analyze.py` | `156e40edbf` | the `charitable()` definition (`1 - X/<C_law/M_b>` with cycle weights) that fixes the clause-2 normalization of this lane's criteria section 4 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/REPORT.md` | `457d703426` | the continuation arms, `D_3` UNCHANGED `<= 1.168 %`, the wall-off termination at `log M_b = 9` (D7), the "no stored surface at 10.75" (D5) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/QW5_G11A_WITNESS_results.json` | `dcc4d55139` | its `C5` line: "R3 86.53 kpc" and `C_law/M_b 0.104806` at the fold — read as context, no number taken |

## The device and its stored runs

| file | pin | what was taken |
|---|---|---|
| `fable52_push/FLD1_fold_reach/fld1_shells.py` | `0d9227c7d5` | the 2400-shell S-cos device executed by `scripts/qw7d_engine.py` |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py` | `c7b3195af1` | CSD1's text insertions (`A = 11.3`, the `nhit` wall counter, the 72-column accounting) that the engine applies |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_canonical_M10.45_N2400_A11.3.json` | `031674b8b5` | the null control C1/G1 (bit-identical) and the `10.45` `R_3` series for S2 |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_alt_M10.45_N2400_A11.3.json` | `031674b8b5` | the `10.45` alt `R_3` series for S2 |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_canonical_M11.5_N2400_A11.3.json` | `031674b8b5` | the `11.5` canonical `R_3` series for S2 |
| `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs/csd1_alt_M11.5_N2400_A11.3.json` | `031674b8b5` | the `11.5` alt `R_3` series for S2 |
| `closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json` | `c4008a456c` | the two footings' `h`, `omega_d`, `omega_b` |

## Read for context, no number used

| file | pin | why |
|---|---|---|
| `qwen_4_push/glm_suggestions/01_CLOSURE_STEPS.md` | untracked | suggestion file, not a record object; its S3 step names the "epoch-dependent share" idea, which this lane does not run |
| `qwen_4_push/glm_suggestions/05_REOPENED_CEILING.md` | untracked | same; its F3 line restates the 1.6577x / 1.8299x gap |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/g0bf_cosmo.out` | `cadf1c7f78` | the printed `C_law/M_b` and grid lines, consistent with the JSON |

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
