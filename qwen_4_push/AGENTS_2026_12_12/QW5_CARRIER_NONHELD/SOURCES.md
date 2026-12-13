# QW5_CARRIER_NONHELD · SOURCES

Every record or sibling file read for this lane, with the commit at which it was read (branch main). All are
READ-ONLY; none was edited. Pins were taken with `git log -1 --format='%h %cs' -- <path>` at run time.

## Wave and brief

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 393f0a9049 2026-12-11 | the shared wave rules, words, commit discipline |
| qwen_4_push/AGENTS_2026_12_12/WAVE5.md | 6dfecff195 2026-12-12 | the wave-5 dispatch and this lane's frame |
| qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md | f284d81e42 2026-12-12 | the open list (this lane is its "non-held a_c != 0 carrier") |
| qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md | 4517c75aa0 2026-12-12 | the H2 u^2 correction (carried into every use of p) |

## The physics the lane derives from

| file | pin | used for |
|---|---|---|
| astra_63_push/THEORY.md | fbb4b0d5be 2026-12-11 | the non-held local system (p = (Q-C)/x^2, S_r = a_c+g = a0 p/(1-\|p\|), C_r = 4 pi r^2 rho/M), the F[C,Q] split, the held limit C = T^2/(T+x^2)-1, the 99% certificate and its z'(0) premise |
| astra_63_push/CLOSURE.md | 6d19b7f2a9 2026-12-11 | sections 1-2: endpoint inequality, carrier-first prescription, G11a/G13a conditions |
| astra_63_push/WAVE4_CLOSE.md | a1c1173e52 2026-12-12 | item 2: preserve the six fitted scores as controls; require a dynamically produced profile with matched donors |
| astra_63_push/ONE_SHOT.md | 74fbabafbb 2026-12-11 | the six compensated scores (70.591 / 68.409 / 72.352 / 71.853 / 72.916 / 68.451), the shell layout, the debit convention, the obstruction in words |
| closure_2026_12_10/FDP1_field_depletion_cost/A2/RESULT.md | 35a2a6c817 2026-12-11 | the held affine relation, flat_zone_negative (the held class's own obstruction, cited not used) |
| astra_63_push/Unheld.lean | fbb4b0d5be 2026-12-11 | the record's snapshot chain and its hlock (the sign convention of the non-held radial equation) |

## The data machinery (read-only, run unchanged)

| file | pin | used for |
|---|---|---|
| astra_63_push/compensated_results.json | 74fbabafbb 2026-12-11 | the six stored `static` records at log10 M_b = 10.75, z = 0.3: x_ta, T = (A, B), carrier |
| astra_63_push/compensated.json | 74fbabafbb 2026-12-11 | the shell edges 0.12 .. 0.80, donor edges [1, 3.5], the tenths table (row [2,2,2,0,4] at 10.75), mass cuts |
| astra_63_push/certify.py (`static`) | 74fbabafbb 2026-12-11 | the point-baryon split, the row indexing, "the debit starts at 1" |
| astra_63_push/shells.json | 24b957ae51 2026-12-11 | the committed adopted table (A6a machinery control at m = 0.9 and 1.0) |
| astra_63_push/variants.json | f700a12b4a 2026-12-11 | the committed base chi2 and group z (A6a machinery control) |
| astra_63_push/population.py | 74fbabafbb 2026-12-11 | run unchanged into a scratch directory outside the repository |
| astra_63_push/response.py | 74fbabafbb 2026-12-11 | run unchanged; its own asserts reproduce variants.json to < 1e-6 |
| astra_63_push/replay.py | 24b957ae51 2026-12-11 | the data source of the two scripts above (not re-implemented) |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py | 2b49fa87e9 2026-11-29 | node_params, M3 (the adopted-layout cold enclosed mass), exactly as certify.py `static` uses them |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz | 2b49fa87e9 2026-11-29 | the node grid (LMG, ZG) and the adopted layout parameters |

## Sibling lanes (read-only)

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/REPORT.md | 9a2f96ec72 2026-12-12 | the held-family NO-GO (ratio window, reach law u_max = z_1/eta, six W1 FAIL) and the named open step this lane takes |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/DEPARTURES.md | dde82898b8 2026-12-12 | the held lane's own departures (D5 frozen-node projection, cited as diagnostic) |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/FROZEN_CRITERIA.md | 1b2e449824 2026-12-12 | the frozen test suite this lane re-uses (two-radius, six W1 CENTRAL, held audit) |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/scripts/qw5_solve.py, qw5_score.py | 9a2f96ec72 2026-12-12 | the cell-parameter, apparent-mass and scoring patterns (read, not copied wholesale) |
| qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/REPORT.md | 89f8dce588 2026-12-11 | the amplitude obstruction, the compensated shell table and the K7 structural note (cited) |

## What was NOT read or NOT used

- No new survey, catalogue or external data (no network at all).
- `astra_63_push/Bridge.lean`, `Moving.lean`, `check_bridge.sh` were not re-run: this lane does not touch the
  moving solution or the H1-H6 premises.
- The held lane's ratio window [64/125, 1] is used only as a printed diagnostic (DEPARTURES D1/D2 of the
  held lane are about its own frozen text; nothing here re-opens them).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
