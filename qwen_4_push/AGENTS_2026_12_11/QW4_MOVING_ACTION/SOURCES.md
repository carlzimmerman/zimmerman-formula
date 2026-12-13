# QW4_MOVING_ACTION — SOURCES

Every record file read for this lane, with the commit pin of its last change at result time
(git log -1 --format=%h -- <path>, branch main). Read-only; nothing outside this lane folder
was modified.

| file | commit pin |
|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | wave brief (read first) |
| qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/FROZEN_CRITERIA.md | 6d219c5136 (frozen, not edited) |
| astra_63_push/CHAIN.md | d8af70267a |
| astra_63_push/MOVING_CRITERIA.md | 1e140e2024 |
| astra_63_push/Moving.lean | d8af70267a |
| astra_63_push/Unheld.lean | fbb4b0d5be |
| astra_63_push/THEORY.md | fbb4b0d5be |
| astra_63_push/unheld.py | fbb4b0d5be |
| astra_63_push/compensated_results.json | 74fbabafbb |
| qwen_4_push/instructions_from_astra/00_README.md | d8af70267a |
| qwen_4_push/instructions_from_astra/01_TASKS.md | 1e140e2024 |
| qwen_4_push/instructions_from_astra/02_EXPLICIT_WITNESS.md | d8af70267a |
| closure_2026_12_10/DJN1_dynamic_join/DJN1.lean | bd4bd95a69 |
| closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md | 1897c6f44e |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz | 2b49fa87e9 |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py | 2b49fa87e9 |
| closure_2026_12_11/SLP1_radial_slip/build_slp1.py | build pattern for build_qw4.py |

Lean toolchain read from the record: fable_independent_2026/lean_2026/lake-manifest.json,
Mathlib revision 85e3a25e006c35636f0e53b0e9296caca2685bc0; Lean 4.34.0-rc2
(commit 6a10ac8c22beadecabdbb0919c2b50214762f91d).

Numeric inputs of the six-row certificate: rgk1_layout.npz at the frozen node
(log10 M_b = 10.75, z = 0.3), mode 1; adopted SI convention MPC = 30857 * 10^18 m; MKV1
conditional benchmark mu = 198/Mpc. The grid floats enter as exact bit-pattern rationals; a
12-significant-digit decimal pass is reported as robustness only.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
