# QW5_CARRIER_STATIONARY · SOURCES

Every record or sibling file read for this lane, with the commit at which it was read (branch main). All are
READ-ONLY; none was edited. Pins were taken with `git log -1 --format='%h %cs' -- <path>` at run time. Paths
are repo-relative. No network was used.

## Wave and brief

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 393f0a9049 2026-12-11 | the shared wave rules, words, commit discipline, the standing physics |
| qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md | 7afe927836 2026-12-12 | the open list; global stationarity of `F[C,Q]` is its named item |

## The physics the lane tests

| file | pin | used for |
|---|---|---|
| astra_63_push/THEORY.md | fbb4b0d5be 2026-12-11 | the `F[C,Q]` split, `W`, `W′`, `W″`, the fixed-`Q` Dirichlet statement ("minimize over C with matching boundary values on a finite annulus"), the second variation, the "smooth interior fields with one-sided limits at the edges" scope, and the sentence that strict convexity at fixed `Q` says nothing about the stability of `Q` itself |
| astra_63_push/compensated_results.json | 74fbabafbb 2026-12-11 | the six stored `static` records at log10 M_b = 10.75, z = 0.3 (x_ta, T = (A,B), carrier), read through the committed RGK1 machinery |
| astra_63_push/compensated.json | 74fbabafbb 2026-12-11 | shell edges `[0.12, 0.20, 0.30, 0.42, 0.60, 0.80]`, donor edges `[1, 3.5]`, the tenths table (row `[2,2,2,0,4]` at 10.75), mass cuts |
| astra_63_push/population.py | 74fbabafbb 2026-12-11 | read only (the charge/shell tables; no survey re-implementation in this lane) |
| astra_63_push/response.py | 74fbabafbb 2026-12-11 | read only (the same) |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py | 2b49fa87e9 2026-11-29 | `node_params`, `M3` (the adopted-layout cold enclosed mass), exactly as `certify.py` `static` uses them |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz | 2b49fa87e9 2026-11-29 | the node grid (`LMG`, `ZG`) and the adopted layout parameters |

## The member and its construction

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/REPORT.md | 183b5fcafa 2026-12-12 | the full member, its stored numbers, its join data, its open item 3 (the question this lane freezes) |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/FROZEN_CRITERIA.md | 4ddab68c5b 2026-12-12 | the frozen QW5_INNER_MATCH construction this lane reconstructs |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json | 183b5fcafa 2026-12-12 | the stored member values used only as the S1 control |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5IM_SOLVE.out | 183b5fcafa 2026-12-12 | the stored `C(0.8x)`, `C(x)`, `C(3.5x)` capture used as the S1 control |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5IM_DERIVE.out | 0ee9ada7cc 2026-12-12 | the inner derivation read for conventions (independently re-derived here) |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5IM_TWINS.out | 0ee9ada7cc 2026-12-12 | the sibling twin pattern read for conventions only |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/scripts/qw5im_common.py, qw5im_solve.py | 0ee9ada7cc / 183b5fcafa 2026-12-12 | the cell-parameter, annulus-BVP and root-scan patterns; independently re-implemented in `scripts/qw5cs_common.py`, no file copied |

## The annulus member's own lane

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/FROZEN_CRITERIA.md | ffea781f25 2026-12-12 | the `F[C,Q]` split and the carrier-first equations, `C = 0` at both faces, "the unique stationary point of `F[C,Q]`" |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/REPORT.md | 9db154b619 2026-12-12 | the annulus member and its stored numbers |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json | 68a731632c 2026-12-12 | the stored annulus values (`C(0.8x)`, `C(x)`) and the six-cell parameters |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/scripts/qw5nh_solve.py | 68a731632c 2026-12-12 | read for the BVP pattern only (independently re-implemented) |

## Carrier-first convention

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/FROZEN_CRITERIA.md | fc09dd2e05 2026-12-11 | the carrier-first convention and the held-equation audit machinery (read for convention only; no held claim is made here) |
| qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/REPORT.md | 89f8dce588 2026-12-11 | the amplitude obstruction and the compensated shell table (cited, not re-derived) |

## Lean toolchain

| file | pin | used for |
|---|---|---|
| fable_independent_2026/lean_2026/lake-manifest.json | 358768f02a 2026-09-13 | the pinned Mathlib revision `85e3a25e006c35636f0e53b0e9296caca2685bc0`; the Lean toolchain is `leanprover--lean4---v4.34.0-rc2` |

The Lean build ran from source into an empty folder OUTSIDE the repository; `LEAN_PATH` was
`<out>:<Mathlib and its dependencies>`, with the record's own `.lake/build` folder removed. The record's Lean
modules were not imported and no record file was edited.

## What was NOT read or NOT used

- No new survey, catalogue or external data (no network at all).
- No record file was edited; the QW5_INNER_MATCH, QW5_CARRIER_NONHELD, QW4_CARRIER_BUILD and RGK1 files are
  read-only inputs.
- The `mu` ladder, the moving solution, formation history and the six fitted scores are outside this lane; the
  scores are controls only.
- `astra_63_push/Bridge.lean`, `Moving.lean`, `check_bridge.sh`, `Unheld.lean`: not run; this lane does not
  touch the moving solution, the H1-H6 bridge or the certificate chain.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
