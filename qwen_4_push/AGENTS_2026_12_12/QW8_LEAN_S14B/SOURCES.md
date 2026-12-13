# QW8_LEAN_S14B · SOURCES

Every record file this lane read, with its commit pin (branch `main`, HEAD `255f94e55d` at the time
of writing; the lane's own commits are `ea66d74316` (criteria) and the result commit on top). Files
written by this lane are listed last. Nothing here is adopted.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

## The spec and the house rules

| file | pin |
|---|---|
| `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` (pillar 29) | `f6b9c00084` |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (house rules) | `393f0a9049` |
| `qwen_4_push/AGENTS_2026_12_11/WAVE_STATUS.md` | `f1bc3ef2b5` |

## The S14b record this lane builds on (read-only)

| file | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/FROZEN_CRITERIA.md` | `044d4078be` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/REPORT.md` | `109eb835dd` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md` | `3f627192cd` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/S14bT_Shell.lean` | `7c7c4ff736` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/S14bT_Polar.lean` | `7c7c4ff736` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/S14bT_Gap.lean` | `7c7c4ff736` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/S14bT_Space.lean` | `7c7c4ff736` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/S14bT_Trace.lean` | `7c7c4ff736` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/S14bT_Witness.lean` | `7c7c4ff736` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/S14bT_Close.lean` | `3f627192cd` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/build_s14bt.py` (build pattern copied) | `3f627192cd` |

## The adjoining record files read for scope and status

| file | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_ELV1_FINISH/REPORT.md` (Morawetz/energy status) | `482baa2616` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_LEAN_LAGRANGE/FROZEN_CRITERIA.md` | `9d9dd83f8f` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_LEAN_LAGRANGE/REPORT.md` (`QW6Lag.Residual`, 27 fields) | `54e4f9f8b2` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/REPORT.md` (C23, `hC1Slice` premise) | `599dac6cf8` |

## Record Lean sources in the import closure (read-only, hashed by the run)

| file | pin / hash |
|---|---|
| `deepseek_push/AGENTS_2026_12_10/SPINE3/S14b_formdomain.lean` | `0a081dc8fc` |
| `closure_2026_12_11/SPINE4_lean_foundations/S14b/EuclideanRay.lean` | **untracked**; SHA-256 `7e813f5617956019…b39e896` |
| `closure_2026_12_11/SPINE4_lean_foundations/S14b/PolarGap.lean` | **untracked**; SHA-256 `1c944cec307fc7d0…37ffae9` |
| `fable_independent_2026/lean_2026/SOB1/Direct.lean`, `SOB1/Diag.lean`, `SOB1/Torus.lean` | in the lake project (pins not per-file; see anchors) |
| `fable_independent_2026/lean_2026/DRV1/{Law,Field,Scale,Phantom,Lensing,Solar,Cosmo,Spine,Health,PPN,Disc,Perturb,PNDerive,Scalar,G8bChain}.lean` | same |

The two `SPINE4` files are **untracked in the working tree** (`git status` shows
`?? closure_2026_12_11/SPINE4_lean_foundations/`), so no commit pin exists for them; the run's own
SHA-256 capture (`qw8_s14b_anchors.out`, 28/28 unchanged before = after) is the pin this lane can
honestly cite. The full SHA-256 list of all 28 record sources in the import closure is in
`qw8_s14b_anchors.out`.

## Mathlib (pinned revision `85e3a25e006c35636f0e53b0e9296caca2685bc0`, `lake-manifest.json`)

Read for the statements the lane uses or names as gaps:

- `Mathlib/MeasureTheory/Measure/OpenPos.lean` — `Measure.eqOn_open_of_ae_eq` (line 116),
  `IsOpen.measure_pos` (line 47).
- `Mathlib/MeasureTheory/Constructions/HaarToSphere.lean` — `toSphere.instIsOpenPosMeasure` (line 75),
  `toSphere_apply_univ` (line 87).
- `Mathlib/MeasureTheory/Function/LpSpace/Basic.lean` — `MemLp.toLp_add` (line 127),
  `MemLp.toLp_const_smul` (line 475), `Lp.ext` (line 145), `MemLp.coeFn_toLp`.
- `Mathlib/MeasureTheory/Function/LpSeminorm/Basic.lean` — `MemLp.of_bound` (line 549).
- `Mathlib/Topology/Separation/Hausdorff.lean` — `Set.EqOn.closure` (line 505).
- `Mathlib/Topology/Order/DenselyOrdered.lean` — `closure_Ioo` (line 72).
- `Mathlib/Analysis/Real/Sqrt.lean` — `Real.le_sqrt` (line 240), `Real.sqrt_le_sqrt`.
- `Mathlib/Analysis/Calculus/BumpFunction/Basic.lean` — `ContDiffBump` fields (line 70),
  `one_of_mem_closedBall` (line 137), `tsupport_eq` (line 157).
- `Mathlib/Analysis/InnerProductSpace/Calculus.lean` — `contDiff_norm_sq` (line 140).
- `Mathlib/MeasureTheory/Integral/Bochner/Basic.lean` — `integral_const` (line 954).
- `Mathlib/MeasureTheory/Integral/DivergenceTheorem.lean` — **the gap**: the divergence theorem is
  box-only (`integral_divergence_of_hasFDerivAt_off_countable`, line 266); no ball version.
- `Mathlib/MeasureTheory/Function/ContinuousMapDense.lean` — **the R1 gap**:
  `MemLp.exists_hasCompactSupport_eLpNorm_sub_le` (line 135) is continuous, not `C_c^∞`.
- `Mathlib/Analysis/Calculus/BumpFunction/Convolution.lean` — `ContDiffBump.convolution_tendsto_right`
  (line 87), the smoothing half of the `C_c^∞`-density that Mathlib does not assemble.
- `Mathlib/MeasureTheory/Function/L2Space.lean` — `integral_eq_zero_of_forall_integral_inner_eq_zero`
  (line 94), the other R1 gap (against all of `L²`, not against test functions).

## Written by this lane

`FROZEN_CRITERIA.md` (`ea66d74316`), `QW8Tr_Trace.lean`, `QW8Tr_TraceW.lean`,
`QW8Tr_Nonzero.lean`, `build_qw8.py`, `qw8_s14b_results.py`, `twins/QW8Tr_T1..T5_*.lean`,
`twins/controls/QW8Tr_C1..C5_*.lean`, and the captures `qw8_s14b_build.out`,
`qw8_s14b_axioms.out`, `qw8_s14b_twins.out`, `qw8_s14b_anchors.out`,
`QW8_LEAN_S14B_results.json`, this file, `REPORT.md`, `DEPARTURES.md`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
