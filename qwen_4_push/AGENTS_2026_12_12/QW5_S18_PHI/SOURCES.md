# SOURCES — QW5_S18_PHI

Every record file read for this lane, with the commit that last touched it. Repo root: the shared worktree of
`zimmerman-formula` on branch `main`. Lane HEAD at the criteria commit: `0f1cf14bb4` (`FROZEN_CRITERIA.md`,
committed alone). Everything outside this lane folder is read-only for this lane.

| file | last commit | note |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | the shared wave brief |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `02abf2c08c` | wave-5 status; the new-lane list naming S18_PHI |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | the wave-5 dispatch record |
| `qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md` | (read) | orientation only; no codex content enters this lane |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/REPORT.md` | `dd358485a1` | the OPEN item this lane discharges (item 1 of "What is OPEN, named") |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/DEPARTURES.md` | `dd358485a1` | D3: the interchange port is OPEN, the bridge is the named missing step |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/SOURCES.md` | `dd358485a1` | the wave-4 import closure and pins |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/FROZEN_CRITERIA.md` | `adb488d709` | the wave-4 targets and words (read for the shape of the frozen outcomes) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/QW4S18_Integrated.lean` | `dd358485a1` | IMPORTED: `pgChart`, `isOpen_pgChart`, `VarPG`, `HilbertIntegratedPG`, `Jfl_*_pg`, `div_integral_zero_pg`, `gravity_first_variation_zero_pg`, `matter_hasDeriv_pg` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/QW4S18_MatterPG.lean` | `dd358485a1` | IMPORTED: `chart_identity_pg`, `Dfv_off_pg`, `matter_first_variation_zero_pg` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/build_s18.py` | `dd358485a1` | the build pattern copied and adjusted by `build_s18_phi.py` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/make_results_s18.py` | `dd358485a1` | the results-JSON pattern |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/twins/*.lean`, `twins/controls/*.lean` | `dd358485a1` | the twin/control pattern (bump witness) |
| `closure_2026_12_11/SPINE4_lean_foundations/S18/PGHorizon.lean` | untracked in the worktree | `pgRadii`, `isOpen_pgRadii`, `shift_contDiffAt`, `det_inverse_neg_pg`, `matter_action_EL_pg`, `sds_action_EL_pg`; imported as `S18.PGHorizon` and SHA-256 anchored |
| `fable_independent_2026/lean_2026/BHS1/Stationary.lean` | `4f1eb516e7` | A7: `Var`, `VarOK`, `kj`, `j0`, `jline`, `Jp`, `Phi`, `Dfv`, `Jfl`, `cont_Ldens`, `Jp_cont`, `window`, `carriers_cont`, `lip_bound`, `Phi_cont`, `action_hasDeriv`, `first_var_line` — the block ported here |
| `fable_independent_2026/lean_2026/BHS1/Variations.lean` | `4f1eb516e7` | A5/A6: `D6`, `Jet`, `Ldens`, `Lmu`, `Tm`, `j0`, `Q_j0`, `q_j0`, `det_j0`, `Sg_j0`, `gi_eq`, `Ldens_P0` |
| `fable_independent_2026/lean_2026/BHS1/Covariant.lean` | `4252c0f0ea` | `pd`, `pd_congr`, `pdT`, `Tc`, `wS`, `vS`, `fS`, `US`, `US_ne`, `US_w` |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_Defs.lean` | `5d9e2a370b` | `cj`, `bj`, `vj`, `MBg`, `MVar`, `dSm`, `DmVal`, `lam0` — the FEQ1 vocabulary of the bridge |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_Main.lean` | `5d9e2a370b` | `matter_variation` (reached by `matter_hasDeriv_pg`) |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Defs.lean` | `ca4a122ffc` | `Field`, `Background`, `Variation`, `vary`, `mat`, `dS` |
| `closure_2026_12_11/BHW1_hole_wide_chart/BHW1.lean` | `3b94fa967d` | `UW`, `wide_background`, `wide_total_stationary` (the wave-4 lane uses them; reached by import) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_CHART_DENSITY/REPORT.md` | (read) | orientation only: a DIFFERENT density question (SLP1 `Dbulk` vs HIL1 `LEH`), not the A7.Phi bridge; nothing of it is cited |

The two imported wave-4 lane modules are **read-only**: this lane does not edit them, and `build_s18_phi.py`
records their SHA-256 before and after the run in `qw5_s18_phi_anchors.out` together with every record source
in the import closure.

Pins of the wider record read for orientation only (not imported, not cited as hypotheses): the SPINE4 row
table (README) and the `closure_2026_12_10/DRV1_derivation_spine/RESULT.md` count quoted in the wave-4 REPORT.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
