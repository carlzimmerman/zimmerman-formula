# QW6_LEAN_LAGRANGE — SOURCES

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L1 + L3/B4). Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled:
canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

## 1 · The brief and the plan

| file | pin | what was taken from it |
|---|---|---|
| `qwen_4_push/AGENTS_2026_11/BRIEF.md` | `393f0a9049` | house style, commit discipline, Lean-lane requirements, the termination line |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` | `a3e316fc83` | the tally (10/4/2/1), the certified index, the in-flight lanes, what the word may not touch |
| `qwen_4_push/neon_suggestions/02_LEAN4_CERTIFICATION_BLUEPRINT.md` | untracked at read time (no commit) | L1 steps 1–5 (the Lagrangian route), L3 (the tube lemma and the Wlaw drop-in), B4 |

## 2 · The record modules the lane imports (READ-ONLY, compiled from source)

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/QW5Chain5Core.lean` | `c0e4fda0f3` | `MovingFields` (E1, E2, E4, the cap), `LocalMovingContinuation`, the named `ShortTimeCoupledSolution`, `bivariate_hasDerivAt` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/QW5Chain5Fields.lean` | `c0e4fda0f3` | `hasDerivAt_primitive_pos`, `constraint_green`, the s↔u dictionary (context) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/QW5ShortTimeType.lean` | `5bd8e7fc43` | `characteristic_charge`, `characteristic_velocity`, `slope_lipschitz`, `p_form` — the Lagrangian reduction of the frozen system |
| `qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/QW5ShortTimeGreen.lean` | `5bd8e7fc43` | `greenField`, `greenField_ode`, `green_representation`, `green_integral_bound`, `slice_source_lipschitz` — the carrier's Green operator (and the evidence that it needs the source, DEPARTURES D1) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/QW5ShortTimePicard.lean` | `5bd8e7fc43` | `picard_local`, the printed `MethodOfLines` bundle (the bundle this lane replaces with proved constants) |

## 3 · The record's report text (read, not imported)

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/REPORT.md` | `5bd8e7fc43` | the six-clause bundle, the measured `M`/`L`/`T*`, the named step ("construct the C¹ slice Banach space and the method-of-lines map"), the C¹ statement of section 5.1 |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` | `a3e316fc83` | the CHAIN5 status line: "the CHAIN5 step is now a standard PDE theorem, one Mathlib construction left" |

## 4 · B4 / Wlaw (read, cited, not imported)

| file | pin | what was taken |
|---|---|---|
| `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Defs.lean` | `f61d6e910c` | the record's `Wlaw a0 K s = a0^2/K * (-(s/a0) - log (1 - s/a0))`, copied verbatim at `a0 = 1` (`QW6B4.wlaw`, with `wlaw_eq_SRA1` proving the identity) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_WLAW_LOCAL/REPORT.md` | `d069450d3b` | the published B4 gap, the four record theorems' names, the truncation route and the radius `r = a0/2` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_WLAW_LOCAL/QW4W_Local.lean` | `d069450d3b` | the hypothesis replacement this lane transfers from `Ioo (-1) 1`: `ContinuousOn W (Icc (-r) r)` at `r < 1`; the four `wlaw_*` instantiations cited in DEPARTURES D6 |
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | M1–M4 (the frozen system the Lagrangian form is written for) |

## 5 · Toolchain and build inputs

| item | value |
|---|---|
| Lean | `leanprover/lean4:v4.34.0-rc2` (from `fable_independent_2026/lean_2026/lean-toolchain`) |
| Mathlib | `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`) |
| build inputs | `lake env printenv LEAN_PATH` from `fable_independent_2026/lean_2026`, with every entry under that tree's `.lake/build` removed — so neither the record's own compiled artifacts nor any earlier lane's are used |

## 6 · What was NOT read

No file outside the repository was read. `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/` and the
SRA1/FEQ1/HIL1/BHW1 stationarity modules themselves were **not** read for content: the lane takes
their hypotheses from `QW4_WLAW_LOCAL`'s printed statement of them (section 4 above), and DEPARTURES
D6 records that the application is by citation. No Zenodo note, no `.tex`, no data file.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
