# QW5_Q2NEG · SOURCES

Every record or sibling file read for this lane, with the commit at which it was read (branch main).
All are READ-ONLY; none was edited. Pins were taken with `git log -1 --format='%h %cs' -- <path>` at
run time. Paths are repo-relative.

## Wave and brief

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 393f0a9049 2026-12-11 | the shared wave rules, words, commit discipline, the standing physics |
| qwen_4_push/AGENTS_2026_12_12/WAVE5.md | 6dfecff195 2026-12-12 | the wave-5 dispatch and this lane's frame |
| qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md | 7afe927836 2026-12-12 | the open list; this lane is its item "the q2 < 0 inner family beyond degree-7" |

## The physics the lane derives from and tests

| file | pin | used for |
|---|---|---|
| astra_63_push/THEORY.md | fbb4b0d5be 2026-12-11 | the non-held local system (`p = (Q-C)/x^2`, `|p| < 1`; `S_r = a_c+g = a0 p/(1-|p|)`, `rho_r = -(mu^2/K) S_r`; `C_r = 4 pi r^2 rho/M`), the `F[C,Q]` split, the held limit, the 99% certificate and its `z'(0)` premise |
| astra_63_push/CLOSURE.md | 6d19b7f2a9 2026-12-11 | section 1: the carrier-first convention (build ONE enclosed carrier, invert the split to the apparent profile) |
| astra_63_push/ONE_SHOT.md | 74fbabafbb 2026-12-11 | the six compensated scores (70.591 / 68.409 / 72.352 / 71.853 / 72.916 / 68.451), the shell layout, "the debit starts at 1" |
| astra_63_push/compensated_results.json | 74fbabafbb 2026-12-11 | the six stored `static` records at log10 M_b = 10.75, z = 0.3 (x_ta, T, carrier) |
| astra_63_push/compensated.json | 74fbabafbb 2026-12-11 | shell edges 0.12 .. 0.80 in x_ta, donor edges [1, 3.5], the tenths table at 10.75, the mass cuts |
| astra_63_push/certify.py (`static`) | 74fbabafbb 2026-12-11 | the point-baryon split, row indexing, the debit convention |
| astra_63_push/population.py | 74fbabafbb 2026-12-11 | run UNCHANGED into a scratch directory outside the repository (Z7a) |
| astra_63_push/response.py | 74fbabafbb 2026-12-11 | run UNCHANGED; its own asserts reproduce variants.json to < 1e-6 (Z7a) |
| astra_63_push/replay.py | 24b957ae51 2026-12-11 | the data source of the two scripts above (not re-implemented) |
| astra_63_push/shells.json | 24b957ae51 2026-12-11 | the committed adopted table (Z7a machinery control at m = 0.9 and 1.0) |
| astra_63_push/variants.json | f700a12b4a 2026-12-11 | the committed base chi2 and group z (Z7a machinery control) |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py | 2b49fa87e9 2026-11-29 | `node_params`, `M3` (the adopted-layout cold enclosed mass), exactly as certify.py `static` uses them |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz | 2b49fa87e9 2026-11-29 | the node grid (LMG, ZG) and the adopted layout parameters |

## Sibling lanes (read-only)

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/FROZEN_CRITERIA.md | ffea781f25 2026-12-12 | the frozen A2-A7 thresholds, the A6 protocol, the origin lemma text this lane re-derives |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/REPORT.md | 9db154b619 2026-12-12 | the annulus member, its stored numbers, the named open step (§9.1) this lane takes |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/DEPARTURES.md | 9db154b619 2026-12-12 | D2 (the 0.12 x_ta truncation), D11 (the origin lemma is about the named family), the `q2 <= 0` statement |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json | 68a731632c 2026-12-12 | the stored annulus control values (`C(0.8x)`, `C(x)`) and the six-cell parameters |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/scripts/{qw5nh_solve,qw5nh_derive,qw5nh_score}.py | 68a731632c 2026-12-12 | read for the cell-parameter, BVP and scoring patterns (re-implemented here; no file copied) |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/FROZEN_CRITERIA.md | 4ddab68c5b 2026-12-12 | its C2-C10 thresholds and its frozen degree-7 construction, reproduced here as the F0 control |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/REPORT.md | 183b5fcafa 2026-12-12 | the q2 = 0 FULL member and its numbers; §10.1 is the exact open step this lane takes |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/DEPARTURES.md | 183b5fcafa 2026-12-12 | D4 (no general no-go for all q2 < 0 was claimed) and D3 (the origin classification) |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json | 183b5fcafa 2026-12-12 | the stored F0 numbers (rho0 = +4.30e-3, c3 = +0.018 canonical c) reproduced by control C4 |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_score.json | 0ee9ada7cc 2026-12-12 | the prior lane's six W1 rows (controls only) |
| qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/scripts/qw5im_common.py | 0ee9ada7cc 2026-12-12 | read for its origin series and root rule (independently re-implemented here) |
| qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/FROZEN_CRITERIA.md | fc09dd2e05 2026-12-11 | the carrier-first convention ("zero central mass, nonnegative density, nondecreasing enclosed mass") and the two-radius test definition |
| qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/REPORT.md | 89f8dce588 2026-12-11 | the amplitude obstruction and the compensated shell table (cited, not re-derived) |

## What was NOT read or NOT used

- No new survey, catalogue or external data (no network at all).
- `astra_63_push/Bridge.lean`, `Moving.lean`, `check_bridge.sh`, `Unheld.lean`: not re-run; this lane
  does not touch the moving solution, the H1-H6 bridge or the certificate chain.
- The held window [64/125, 1] is printed only as a diagnostic where the record's own annulus supplies
  it; it is not a non-held criterion.
- No Lean build is claimed. The algebraic layer is sympy literal zeros (`scripts/qw5q2_derive.py`);
  the construction and the battery are numerical (double precision, residuals printed).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
