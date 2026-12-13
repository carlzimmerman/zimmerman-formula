# QW5_FORMATION_ENERGY — SOURCES

Every record file read by this lane, with its commit pin (the last commit touching the file
before this lane's criteria commit `d3ba282801` on branch `main`, 2026-12-12). Read-only
usage everywhere; nothing outside this lane folder was edited, deleted or staged.

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | wave protocol, house style, commit discipline, doors-closed list |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | 28a211c376 | this lane's dispatch (FORMATION_ENERGY), the nine-lane wave-6 frame, the named open it answers |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/FROZEN_CRITERIA.md` | c6fb782dd6 | the frozen system (sections 2, 3), the multi-stream rule, the energy gate M2, the ledger definition |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/REPORT.md` | f63dc6b0f7 | the seven stops, tau* convention dependence, the multi-stream numbers (split lambda_min 3.908e-4, drift 1.512e-3, chatter 52,179, cost +22.07/+25.44 tau), the named opens 2 and 3 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_continuations.out` | f63dc6b0f7 | the published reproduction targets: first crossing 156.4923/180.4009, crossings 52179/51780, drift 1.512e-03, ledger 240 out / 0 in / net -100.0 / residual 9.49e-15 (sha256-anchored in every capture) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/qw5_cont_core.py` | f63dc6b0f7 | the CIC deposit rule and the multi-stream engine structure (re-implemented here, not imported) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md` | f63dc6b0f7 | D8 (the rank force chatters: 193,057 events in 200,000 steps), D10 (M2 FAIL) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/REPORT.md` | 1e7deab602 | named open 5 ("no energy integral exists (time-dependent background, ramped baryon, U(y) not a potential in r); an action-level comoving energy for the S-cos family is open"), the S1/S2/S3 substitutions and the 2400-shell device |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/FROZEN_CRITERIA.md` | 394e65db34 | the device ingredients (A = 11.3, z_i = 10, N = 2400, scaled grid, law on) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/formation_core.py` | f162bb221e | the frozen engine imported read-only (SplitSolver, GridFD, W/W'/W'', second variation, dt rules, monitors); sha256-anchored before and after every section |
| `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/qw4_formation.py` | f162bb221e | the frozen run table and C6 protocol (reproduction context only) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/FROZEN_CRITERIA.md` | a5cf645c36 | the frozen equations, IC family E1, the K-E energy identity and its work terms |
| `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md` | f162bb221e | the seven stops (tau* 134.4199 canonical / 154.9558 alt), K-E1 drift floor 3.318e-04 |
| `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/REPORT.md` | cadf1c7f78 | D_3 = 0.08570 / 0.07770 context only (not moved by this lane) |
| `astra_63_push/THEORY.md` | fbb4b0d5be | `F[C,Q]`, `W(p)`, `W'(p)`, the shell equation, the energy paragraph ("add the stationary F to int[V^2/2 - (1+lambda)/X] dlambda ... the phantom counted once"), the "moving boundaries require the corresponding work terms" caveat |
| `astra_63_push/CHAIN.md` | 6d19b7f2a9 | the action-to-Lean dependency order (step 1: units, action, signs; step 5: energy identity) |
| `astra_63_push/MOVING_CRITERIA.md` | 1e140e2024 | premise H3 (the radial equation in s-form) as used by QW4's exact witness |
| `fable52_push/FLD1_fold_reach/fld1_shells.py` | 0d9227c7d5 | the S-cos initial-data family: `X = logspace(0.03 XM, 15 XM, N)`, `MX = (4 pi/3) nbar0 X^3`, the Hubble start, the ramped baryon mass, the linear background term `A(t) r`, the law `U(y)` |
| `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py` (+ `.npz`) | 2b49fa87e9 | the record's own loader for x_ta, r_M, eta per footing (x >= 112 and muR >= 200 asserted before use) |

Sibling lanes read for coordination only (no result consumed as a number): QW5_CARRIER_DYN,
QW5_S2B_BUILD, QW5_WSEQ as criteria-only folders at various times; no sibling file was
edited, staged or deleted.

No network was used. Every number in this lane is produced by the four committed scripts in
this folder (`qw5_fe_action.py`, `qw5_fe_merge.py`, `qw5_fe_twins.py`, with the shared
`qw5_fe_core.py`) from the read-only inputs above. No number is hard-coded except the
published QW5_FORMATION_CONT values and the frozen QW4 stopping times, which are used only
as reproduction targets and are cited inline with their source (and sha256-anchored).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
