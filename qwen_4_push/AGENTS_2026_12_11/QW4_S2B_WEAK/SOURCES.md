# QW4_S2B_WEAK — SOURCES

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Every record or context file read is
listed with its commit pin. Pins `UNTRACKED-WORKTREE` mean the file was present in the worktree
but not in the Git tree at read time (`git ls-files --error-unmatch` failed); the SHA-256 of the
exact bytes read is given. Nothing outside this lane folder was written. HEAD at read time:
`df14a818f878825999df35a0a260d41fca9f048b`; sibling commits on `main` are expected.

## Lane and context files

| file | pin | SHA-256 (bytes read) |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `1fbf00cdc666b561f334c4748ad6943216801f86` | `f8ad731a47ca85ebf07eabc1795071d0aa943c0793ab50590dd251a91a948941` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S2B_WEAK/FROZEN_CRITERIA.md` | `4b64143650693e99ade3226550ae585f0dbf593c` | `0674c48a7d05d28dad798159886cced169f7b0ee62a70f567e81b2a4ccfadece` |
| `qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md` (B2) | `2e87fa3096964f15a817cfbe2feff85bf7db40e8` | `7d5af834b024179b8f1777b8a5c0f00c469c9abe592e989a4ebc37ac4b701d42` |
| `neon_push/BRIEF_2026_12_11_HONEST_OPEN_ISSUES.md` (§2, §7) | `UNTRACKED-WORKTREE` | `5ae8f0c4569d24b88ba1591ea52658b446a5f1b411c008fc9b6fd9ad16482b0f` |
| `astra_63_push/CLOSURE.md` (§3) | `6d19b7f2a9023b5d8cf022557b5b1e02ee8d6cbc` | `205aae01dcc87e73365b775fbcc2764d6f9fd0de88f394ef4efddbd041e2621e` |

## SPINE4 S2b record (read-only)

| file | pin | SHA-256 |
|---|---|---|
| `closure_2026_12_11/SPINE4_lean_foundations/README.md` | `UNTRACKED-WORKTREE` | `e65c09410412104e8281858cd50dc2b2a5d79ac77fcdd8c850fdeb4197c53011` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/RESULT.md` | `UNTRACKED-WORKTREE` | `85538f69f8163d5325cfb1d2d2e03206b51971bada3b8228da3c33c9373e0fb2` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/WEAK_EXISTENCE.md` | `UNTRACKED-WORKTREE` | `42f21a74d724bec5eed4c3b9dcaf1c02613928d42f95d2ea6560b4d0b7becd58` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` | `UNTRACKED-WORKTREE` | `7eb30630977f42cded4455eb2bedf6bb6f1fcc4dab09cb2e401fe2d362418b5b` |

## SOB1 / SPINE / DRV1 record (read-only)

| file | pin | SHA-256 |
|---|---|---|
| `closure_2026_12_10/SOB1_sobolev_box/RESULT_A9.md` | `UNTRACKED-WORKTREE` | `d2c6aa0f106a43911f7dbfa48dd8a447c5a06274f708a1fc552af0964feb1e0c` |
| `closure_2026_12_10/SOB1_sobolev_box/RESULT_A5.md` | `UNTRACKED-WORKTREE` | `4087e8e5582f463688607f1e5a845fd4910df93b2f920d9fb9b9d7fceb9db147` |
| `closure_2026_12_10/SOB1_sobolev_box/RESULT_A7.md` | `UNTRACKED-WORKTREE` | `c8929b1dc284a1226ad576f8cea8e6ba7d74231d553dc940b5044099920f55ec` |
| `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` (S2b conventions) | `d1ed594f3e2b130b41889d8676a09033cb5f17db` | `783931843209e688248e2fa7e2284eda1f26025fc1709956735b233b4f4fd21d` |
| `deepseek_push/AGENTS_2026_12_10/SPINE2/SPINE2.md` (§1 S2b) | `e096fab0827080c1db7850ad426035d9666c319d` | `5a51be9be0e064eb4310931e20b45fec914f8c88a7aa3089e2427a1f9fa18d96` |

## Lean infrastructure and build pattern (read-only)

| file | pin | SHA-256 |
|---|---|---|
| `fable_independent_2026/lean_2026/SOB1/Glue2.lean` | `UNTRACKED-WORKTREE` | `c53a2209a1dfac58df886789c03915866e780f98205dada94468b09236e70ebb` |
| `fable_independent_2026/lean_2026/SOB1/Pointwise.lean` | `dc0b13108077e1e63ecb63d4c5085f47d58e8065` | `634b8d8ae1462844c5c9d3c58bb1becec164caf7a3312cad0538a9b216e9b5ee` |
| `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` | `5e1eaeef71f450176813b9949295ed1935d738ab` | `3c54c5f55ec70c8563c1f3cb1f4f85c24bdd7a6f6e5fd302f145efefcd5ab540` |

## Cached Mathlib files inspected for the O1–O9 register (dependency, not record)

At Mathlib revision `85e3a25e006c35636f0e53b0e9296caca2685bc0` (from `lake-manifest.json`):
`Mathlib/Analysis/FunctionalSpaces/SobolevInequality.lean`,
`Mathlib/Analysis/Distribution/Sobolev.lean`,
`Mathlib/Analysis/Normed/Group/Quotient.lean`,
`Mathlib/MeasureTheory/Measure/Dirac.lean`,
`Mathlib/MeasureTheory/Function/LpSeminorm/Basic.lean`,
`Mathlib/MeasureTheory/Integral/IntervalIntegral/{Basic,FundThmCalculus,IntegrationByParts}.lean`,
`Mathlib/MeasureTheory/Integral/Bochner/{Basic,Set}.lean`,
`Mathlib/Topology/Order/Basic.lean`, and keyword searches for
`poincare|wirtinger`, `Orlicz`, `Rellich`, `differenceQuotient`, `mollifier`, `Sobolev`.
No network access was used.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
