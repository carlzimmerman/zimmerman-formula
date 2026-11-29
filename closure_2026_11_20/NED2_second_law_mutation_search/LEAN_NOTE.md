# NED2 Lean certificate (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`NED2.lean` certifies algebra, not physics, and no number or label: the gates' margins (floor, ceiling, the soft line on F = mu sqrt S, the H1 line in w and in F), the STEP fingerprint (only the direction of the power vector matters), crossover (powers add), the grammar's size (360 + 11,520 + 215,040 = 226,920 before fingerprinting) and the null's 90 assignments.
`NED2_MUTATE.lean` is its mutation twin: the same 12 theorems, each with one sign, factor, constant or
inequality changed, so that each must fail. Written for the deposit kit after the lane landed; it edits no lane file.

Compiled with `cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_11_20/NED2_second_law_mutation_search/NED2.lean`:
`compile.txt` ends "exit 0" with no error and no sorry; `compile_MUTATE.txt` ends "exit 1", and every one of the
12 twin theorems has an error line inside its own line range (checked by
`closure_2026_11_20/NED_deposit/lean_work/twin_check.py`).

Theorems: `ned2_N1_floor_margin`, `ned2_N2_ceiling_margin`, `ned2_N3_soft_line`, `ned2_N4_H1_line`, `ned2_N5_H1_in_F`, `ned2_N6_step_direction`, `ned2_N7_powers_add`, `ned2_N8a_arity1`, `ned2_N8b_arity2`, `ned2_N8c_arity3`, `ned2_N8d_total`, `ned2_N9_assignments`.

Not certified: any number of the lane, the shell integrations, the growth integration, the halo model, the data, and
the physics.
