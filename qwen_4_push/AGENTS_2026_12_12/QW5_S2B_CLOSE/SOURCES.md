# QW5_S2B_CLOSE — SOURCES (every file read, with its pin)

Lane QW5_S2B_CLOSE, qwen_4_push wave 2026-12-12. Read-only sources are listed with the last
commit that touched them (`git log -1 --format=%h -- <path>`) and the first 16 hex of their
SHA-256 as read at run time. Files with no commit are untracked in this repository and are marked
`UNTRACKED`; their SHA-256 is the whole identification. Nothing in this list was edited by this
lane.

## Briefs and boards

| file | commit | sha256 (16) |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | `7683d4c234f83b05` |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | `f1010cb8d01f85db` |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `f284d81e42` | `ec35f65a29668a64` |

## Wave-5 lane QW5_S2B_BUILD (read in full; the frozen floor)

| file | commit | sha256 (16) |
|---|---|---|
| `QW5_S2B_BUILD/FROZEN_CRITERIA.md` | `653d34e664` | `555e0c0419ad78df` |
| `QW5_S2B_BUILD/REPORT.md` | `67db71b7c1` | `d89f79d6cc3a80a4` |
| `QW5_S2B_BUILD/QW5S2B_Floor.lean` | `45bb388021` | `9ba87e5ffef9ef00` |
| `QW5_S2B_BUILD/QW5S2B_Space.lean` | `45bb388021` | `459edc0fb5d467ed` |
| `QW5_S2B_BUILD/QW5S2B_Phi.lean` | `45bb388021` | `d545888940602520` |
| `QW5_S2B_BUILD/QW5S2B_Energy.lean` | `45bb388021` | `37a8ffa04154a1b0` |
| `QW5_S2B_BUILD/QW5S2B_Poincare.lean` | `45bb388021` | `b2f019dd548759ab` |
| `QW5_S2B_BUILD/QW5S2B_Witness.lean` | `45bb388021` | `1420156cb58c7b27` |
| `QW5_S2B_BUILD/build_qw5s2b.py` | `45bb388021` | `2029acb86dea6fc3` |
| `QW5_S2B_BUILD/qw5_s2b_build.out` | `67db71b7c1` | (capture of that lane) |
| `QW5_S2B_BUILD/qw5_s2b_axioms.out` | `67db71b7c1` | (capture of that lane) |
| `QW5_S2B_BUILD/qw5_s2b_twins.out` | `67db71b7c1` | (capture of that lane) |
| `QW5_S2B_BUILD/twins/*.lean`, `twins/controls/*.lean` | `67db71b7c1` | (pattern copied) |

## Record modules in the import closure (subset of `SPINE4` / `lean_2026`)

| file | commit | sha256 (16) |
|---|---|---|
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` | UNTRACKED | `7eb30630977f42cd` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/WEAK_EXISTENCE.md` | UNTRACKED | `42f21a74d724bec5` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/RESULT.md` | UNTRACKED | `85538f69f8163d53` |
| `fable_independent_2026/lean_2026/SOB1/Pointwise.lean` | `dc0b131080` | `634b8d8ae1462844` |
| `fable_independent_2026/lean_2026/DRV1/Lattice.lean` | `fd810cfe19` | `06738a5841aa6c86` |
| `fable_independent_2026/lean_2026/DRV1/Law.lean` | (closure, compiled from source) | — |
| `fable_independent_2026/lean_2026/ELV1/Variation3.lean` | (closure, compiled from source) | — |
| `fable_independent_2026/lean_2026/ELV1/FormB3.lean` | (closure, compiled from source) | — |
| `fable_independent_2026/lean_2026/lake-manifest.json` | (Mathlib pin) | `85e3a25e006c` |
| `fable_independent_2026/lean_2026/lean-toolchain` | (Lean pin) | `leanprover/lean4:v4.34.0-rc2` |

The exact SHA-256 of all 12 imported sources, as read before and after the build, is in
`qw5_s2b_close_anchors.out` (identical in both readings).

## Mathlib theorems the lane consumes (by name, for the record's audit trail)

`MeasureTheory.integral_mono_ae`, `integral_sub`, `integral_add`, `integral_div`,
`integral_const_mul`, `integral_const`, `integral_zero_measure`,
`MeasureTheory.integral_eq_zero_iff_of_nonneg_ae`,
`MeasureTheory.integral_pos_iff_support_of_nonneg_ae`, `MeasureTheory.ae_restrict_mem`,
`MeasureTheory.L2.inner_def`, `MeasureTheory.L2.integrable_inner`, `MeasureTheory.Lp.coeFn_add`,
`Lp.coeFn_sub`, `Lp.coeFn_smul`, `MemLp.coeFn_toLp`, `MemLp.of_le_mul`, `MemLp.abs`,
`MemLp.integrable_norm_pow`, `MeasureTheory.memLp_two_iff_integrable_sq`, `memLp_const`,
`abs_real_inner_le_norm`, `real_inner_self_eq_norm_sq`, `Real.norm_eq_abs`, `sq_abs`,
`Metric.isBounded_range_of_tendsto`, `Metric.isBounded_iff_subset_closedBall`,
`banach_steinhaus` (`Mathlib.Analysis.Normed.Operator.BanachSteinhaus`), `exists_lt_of_csInf_lt`,
`csInf_le`, `tendsto_of_tendsto_of_tendsto_of_le_of_le`, `le_of_tendsto_of_tendsto`,
`Filter.liminf_le_liminf`, `Filter.Tendsto.liminf_eq`, `Filter.Tendsto.isBoundedUnder_ge`,
`Filter.eventually_map`, `Filter.eventually_atTop`, `tendsto_one_div_add_atTop_nhds_zero_nat`,
`one_div_le_one_div_of_le`, `UniformSpace.Completion.induction_on`,
`ContinuousLinearMap.le_opNorm`, `UniformSpace.Completion.instNormedSpace`,
`Nat.cast_nonneg`, `Nat.succ_le_succ`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
