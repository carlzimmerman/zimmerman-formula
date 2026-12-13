# QW4_WLAW_LOCAL — SOURCES (every record file read, with commit pin)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Pins are the last commit touching the file at the time of reading (`git log -1 --format=%h -- <path>`), computed in
the lane's run. All are read-only: this lane writes only under `qwen_4_push/AGENTS_2026_12_11/QW4_WLAW_LOCAL/`, and
`qw4wlaw_anchors.out` records the SHA-256 of every record source in the import closure before and after the build.

## Wave and question

| file | pin | what was taken from it |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 1fbf00cdc6 | the wave rules: pathspec commits, standard axioms, zero sorry, twins fail / controls compile, termination line, honest FAIL/OPEN, footings never pooled |
| `qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md` | 2e87fa3096 | the frozen question B4 (the `Continuous W` gap in the four record theorems) |

## The four record statements (never edited)

| file | pin | what was taken from it |
|---|---|---|
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_FRW.lean` | 5d9e2a370b | `frw_field_equations` (line 181): statement, hypotheses, conclusion (R1) |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_Hole.lean` | 5d9e2a370b | `hole_total_stationary` (line 134) (R3); `mvar_of_varOKs`; `bj_hole`; `dSm_hole` |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_Main.lean` | 5d9e2a370b | `matter_variation`, `total_variation`, `field_equations` (the chain the local FRW theorem is derived from), `mvar_nontrivial` |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_MainAux.lean` | 5d9e2a370b | `lip_bound` (the record's own `|eps|` bound, lines 245-314), `carriers_cont`, `Jq_cont`, `bj_P`, `bj_dP`, `window` |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_Defs.lean` | 5d9e2a370b | `cj`, `bj`, `vj`, `MBg`, `MVar`, `dSm`, `dStot`, `FRWData`, `frwG`, `frwU`, `frwTau`, `lam0` |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_Jet.lean` | 5d9e2a370b | `vj_line` (the bridge `vj = jline (bj) (kj)` on the chart), `vj_off` |
| `closure_2026_12_11/FEQ1_field_equations/VERDICT.md` | 5d9e2a370b | the record's own scope words for FEQ1 (P = 0 sector, chart-local, action differences) |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_SdS.lean` | ca4a122ffc | `total_action_stationary` (line 173): statement, hypotheses, conclusion (R2) |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Matter.lean` | ca4a122ffc | `VarOKs` (the smooth class), `Jp_cont`, `action_hasDeriv`, `matter_first_variation_zero` |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Vacuity.lean` | ca4a122ffc | `varOK_trivial` (the zero-variation-only defect; twin T2's source) |
| `closure_2026_12_11/HIL1_hilbert_variation/VERDICT.md` | ca4a122ffc | `varOK_trivial` context: the analytic class holds the zero variation only; the smooth class is the lane's class |
| `closure_2026_12_11/BHW1_hole_wide_chart/BHW1.lean` | 3b94fa967d | `wide_total_stationary` (line 217) (R4); `wide_background`; `UW`; `horizon_variation`; `pt_mem`; `old_sub_wide` |
| `closure_2026_12_11/BHW1_hole_wide_chart/VERDICT.md` | 3b94fa967d | the wide chart's scope (supports may cross the horizon) |

## The law's own potential and its domain

| file | pin | what was taken from it |
|---|---|---|
| `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Defs.lean` | f61d6e910c | `Wlaw` (line 78: `a0^2/K * (-(s/a0) - log (1 - s/a0))`, meaningful for `0 <= s < a0`), `legH`, `pstar` |
| `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Legendre.lean` | 1897c6f44e | `Wlaw_zero`, `Wlaw_hasDeriv`, `lg_W0` (`W'(0) = 0`, the kink absorption), `var_P_law`, `lg_Wline` |
| `closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md` | 1897c6f44e | the lane's statement that the `|P|` kink is absorbed by `W'(0) = 0` |

## Record machinery (BHS1, the base of both chains)

| file | pin | what was taken from it |
|---|---|---|
| `fable_independent_2026/lean_2026/BHS1/Stationary.lean` | 4f1eb516e7 | `Var` (line 309), `kj` (316), `VarOK` (384), `ev_zero` (396), `Jp`/`Phi` (633, 636), `cL` (710), `Ldens_line` (715), `W_line` (153), `small_W`, `cfs`, `W_abs` |
| `fable_independent_2026/lean_2026/BHS1/Variations.lean` | 4f1eb516e7 | `Jet` (with `Pn`, line 216), `Ldens` (227), `j0` (412), `Pn` (216), `W_abs` (288), `W_sqrt` (299), `D6` (381), `isOpen_D6` |
| `fable_independent_2026/lean_2026/BHS1/Covariant.lean` | 4252c0f0ea | `US` (296: `0 < r ∧ 0 < fS M Lam r ∧ fS M Lam r < 1`), `fS` |

## The published gap this lane closes

| file | pin | what was taken from it |
|---|---|---|
| `closure_2026_12_11/FCN2_full_chain_note_v2/FCN2_full_chain_note_2026.tex` | c1e2bfdaee | lines 186-188: the law's own potential "grows without bound as its argument approaches a_0, so it is not continuous on the whole line, and no Lean statement applies these theorems to it" |
| `closure_2026_12_11/BHN2_black_hole_note_v2/BHN2_black_hole_note_2026.tex` | 38f15362c1 | lines 31, 63, 81, 156-157: "Not covered: the law's own potential W (not continuous on the whole line)" |

## Build pattern

| file | pin | what was taken from it |
|---|---|---|
| `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` | 5e1eaeef71 | the build discipline: module index over the record tree plus the lane folders, `-R <root>`, `LEAN_PATH = <out>:<Mathlib>`, the record's own `.lake/build` off the search path, one Lean process at a time, `LEAN_NUM_THREADS=2`, `nice -n 10`, the environment-walking `#audit_axioms` command, the twin/control discipline, the SHA-256 anchors, the `BUILD OK` line |

Toolchain read from the record project (not a record file): `fable_independent_2026/lean_2026/lakefile.toml` and
`lake-manifest.json` — Lean 4.34.0-rc2, Mathlib revision `85e3a25e006c35636f0e53b0e9296caca2685bc0` (the build log
prints both lines).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
