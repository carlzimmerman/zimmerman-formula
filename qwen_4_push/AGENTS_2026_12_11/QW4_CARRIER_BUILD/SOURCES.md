# QW4_CARRIER_BUILD · SOURCES

Every record file this lane read, with the commit pin resolved by `git log -1 --format=%h -- <path>` on branch main
at run time (2026-12-11), and what it was used for. Nothing outside this list was used; nothing here was modified.
Read-only outside `qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/`.

| file | pin | used for |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | `1fbf00cdc6` | wave rules: writing scope, commit discipline, style, footings, termination line |
| qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md | `2e87fa3096` | Claude A2: solve for a nonnegative carrier first, then derive the lens signal, then test the held relation |
| qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD/FROZEN_CRITERIA.md | `fc09dd2e05` | the frozen question, definitions, thresholds (K1–K9), twin, failure rules and word rule; committed alone first and **not edited** |
| astra_63_push/CLOSURE.md | `6d19b7f2a9` | section 1 steps 1–2: the endpoint inequality, the carrier-first instruction, the held equation, the stored deficits |
| astra_63_push/ONE_SHOT.md | `74fbabafbb` | the six-case fit and the obstruction in words ("0.605 to 0.134", "0.334 to −0.060"); the compensation layout (line 25: increments in tenths of X, uniform in volume between 0.12/0.20/0.30/0.42/0.60/0.80 x_ta, totals 1, 1, 1, 0.8); the `all_inner_amplitudes` statement |
| astra_63_push/compensated_results.json | `74fbabafbb` | the six `static` records at log10 M_b = 10.75, z = 0.3: `original`, `T`, `carrier`, `x_ta` (K1–K3, K9) |
| astra_63_push/compensated.json | `74fbabafbb` | `log10_Mb_edges` (mass bins), `shell_edges` (0.12…0.80), `tenths_of_XMb` rows (sums 10, 10, 10, 8 tenths = 1, 1, 1, 0.8 X) |
| astra_63_push/Supply.lean | `74fbabafbb` | `Astra63.carrier`, `static_drop`, `no_static_carrier`, `all_inner_amplitudes` (any common nonnegative amplitude leaves the carrier strictly decreasing); `increments` as integer twentieths [20,20,20,16]; the box hypotheses reproduced as K3 |
| astra_63_push/certify.py | `74fbabafbb` | the `static` hypothesis set reused verbatim: point-baryon split, `total = original + w_row.sum()*X`, `carrier = T^2/(T+x^2) - 1`, box asserts, and the comment "All five added shells have ended by 0.8. The debit starts at 1." |
| closure_2026_12_10/FDP1_field_depletion_cost/A2/RESULT.md | `35a2a6c817` | the held split's provenance, `held_affine` (rho = rho_0 − (m/K)(Phi − Phi_0)), `flat_zone_negative` (a flat cold zone forces negative carrier density in the held class) — the independent statement of the structural kill found here |
| closure_2026_12_10/FDP1_field_depletion_cost/A1/RESULT.md | `cc11a8aa1d` | `static_held`: a held state obeys exactly the equation tested here; matter-frame charge gain forbidden for any W (cited in the open steps, not re-derived) |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py | `2b49fa87e9` | `node_params` and `M3` — the node machinery reused exactly as `certify.py static` uses it |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz | `2b49fa87e9` | the fitted node grid (`foots` = [canonical, alt], `variants` = [c, m, p], `LMG` = 7.00…13.00 step 0.05, `ZG` = 0…0.85 step 0.05); measured properties used in the report: `mode = 1` at every snapped node, `X` constant along the mass axis (59.486124 canonical / 59.502850 alt), `xta(10.75, z=0.3)` = 112.124742 canonical / 123.272717 alt |

Lane-local files written by this run (not sources): `scripts/qw4_build.py`,
`scripts/qw4_machinery_check.py`, `QW4_CARRIER_BUILD.out`, `QW4_MACHINERY_CHECK.out`,
`QW4_CARRIER_BUILD_results.json`, `REPORT.md`, `DEPARTURES.md`, this file, `MUTATE.md`.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
