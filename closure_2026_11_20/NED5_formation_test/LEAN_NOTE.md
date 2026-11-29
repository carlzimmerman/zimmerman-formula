# NED5 Lean certificate (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`NED5.lean` certifies algebra, not physics, and no number or label: the support balance (the C-STATIC equilibrium is the law's held field), the law's root, the point-mass halo identity, W2's target 59.5 (sqrt 14401 - 1) / 2, the ledger's unit G Mb^2 / r_M = Mb v_f^2, D_vir = E_H + (1/2)[sqrt(X(1+X)) + arsinh sqrt X] (PAY1's closed forms), FLD1's wall field a0 / 1.44, and the flicker read.
`NED5_MUTATE.lean` is its mutation twin: the same 8 theorems, each with one sign, factor, constant or
inequality changed, so that each must fail. Written for the deposit kit after the lane landed; it edits no lane file.

Compiled with `cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_11_20/NED5_formation_test/NED5.lean`:
`compile.txt` ends "exit 0" with no error and no sorry; `compile_MUTATE.txt` ends "exit 1", and every one of the
8 twin theorems has an error line inside its own line range (checked by
`closure_2026_11_20/NED_deposit/lean_work/twin_check.py`).

Theorems: `ned5_V1_support_balance`, `ned5_V2_law_root`, `ned5_V3_halo_identity`, `ned5_V4_w2_target`, `ned5_V5_ledger_unit`, `ned5_V6_dvir_over_eh`, `ned5_V7_wall`, `ned5_V8_flicker`.

Not certified: any number of the lane, the shell integrations, the growth integration, the halo model, the data, and
the physics.
