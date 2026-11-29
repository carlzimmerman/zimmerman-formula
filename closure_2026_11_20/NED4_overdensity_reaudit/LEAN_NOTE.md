# NED4 Lean certificate (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`NED4.lean` certifies algebra, not physics, and no number or label: the margin-against-noise rule (PASS / FAIL / UNDECIDED exactly one; a PASS or FAIL outside the noise holds in every variant), the turnaround gate R_set <= R_ta and its 0.9 bracket, the surface margin as the smallest of its rows, a measured-gas bracket as the largest over normalisations, and why a grid-limited turnaround margin only errs low.
`NED4_MUTATE.lean` is its mutation twin: the same 8 theorems, each with one sign, factor, constant or
inequality changed, so that each must fail. Written for the deposit kit after the lane landed; it edits no lane file.

Compiled with `cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_11_20/NED4_overdensity_reaudit/NED4.lean`:
`compile.txt` ends "exit 0" with no error and no sorry; `compile_MUTATE.txt` ends "exit 1", and every one of the
8 twin theorems has an error line inside its own line range (checked by
`closure_2026_11_20/NED_deposit/lean_work/twin_check.py`).

Theorems: `ned4_U1_trichotomy`, `ned4_U2_pass_robust`, `ned4_U3_fail_robust`, `ned4_U4_turnaround`, `ned4_U5_turnaround_bracket`, `ned4_U6_min_rows`, `ned4_U7_max_bracket`, `ned4_U8_grid_limited`.

Not certified: any number of the lane, the shell integrations, the growth integration, the halo model, the data, and
the physics.
