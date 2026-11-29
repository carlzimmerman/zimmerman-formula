# SLR2b Lean certificate (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`SLR2b.lean` certifies algebra (closed forms, identities, inequalities the lane's numbers rest on), not physics, and no
number or label. `SLR2b_MUTATE.lean` is its mutation twin: the same 15 theorems with one factor, sign, exponent or
inequality changed, so each must fail. Written after the lane; it edits no lane file.

## Theorems (15), all closed forms of `slr2b_screen.py`

| theorem | certifies | used by |
|---|---|---|
| `slr2b_B1_zeq_inverse` | ((rhob0 (1+z)^3)/rhob0)^(1/3) - 1 = z for z > -1 (so z_eq(rhob0) = 0) | `zeq`, `rhob`, KA5 |
| `slr2b_B2_track_monotone` | rhob0 (1+z1)^3 <= rhob0 (1+z2)^3 iff z1 <= z2 (a density band maps to a z-window) | K4 background track |
| `slr2b_B3_k2n_window` | a self-similar surface f = q R_ta/R_fold meets E4 <= q k (KiDS) and q f_o <= E1 (forest) for some q > 0 iff E4/E1 <= k/f_o | K2-N window test |
| `slr2b_B4_constant_and_tilt` | no constant f lies in [E4, E1] when E1 < E4; A/(1+z) is nonincreasing in z >= 0 | KA2 |
| `slr2b_B5_k2t_bound` | with R_ta nondecreasing in time, f_ub(Dt) = R_ta(t - Dt)/R_fold(t) is nonincreasing in Dt; the clamp R_ta(t') <= R_ta(t20) for t' <= t20 keeps it an upper bound | K2-T bound, A1 item 1 |
| `slr2b_B6_bound_logic` | f <= f_ub and f_ub < E4 exclude E4 <= f; f_ub <= E1 gives f <= E1 | K2-T necessary / sufficient edges |
| `slr2b_B7_interval` | for nonincreasing f_ub's, the forest edge passing at d1 and the KiDS and RC100 edges passing at d2 make every Dt in [d1, d2] pass all three | K2-T Dt* cells (why one interval) |
| `slr2b_B8_margin` | 1 <= min(k/E4, E1/f_l) iff E4 <= k and f_l <= E1 | K3 / K4 `scan` margin |
| `slr2b_B9_k4_threshold` | rho_th/rhob <= delta_b iff rho_th <= delta_b rhob | K4 threshold `t / rhob(z)` |
| `slr2b_B10_nfw_shape` | 1/(x (1+x)^2) is nonincreasing in x > 0 | `rho_out`, `rset_com` |
| `slr2b_B11_growth_factor` | S = 1/(1+t^2): 0 < S <= 1 and 0 <= 1 - S <= t^2 | growth ODE window, M2 |
| `slr2b_B12_eds_exponent` | P = (3/2 f_b + sqrt(9/4 f_b^2 + 9 f_b f_c))/2 solves P^2 - (3/2) f_b P - (9/4) f_b f_c = 0; p = (-1/2 + sqrt(1/4 + 4P))/2 solves p^2 + p/2 = P | KA3 analytic exponent (the script writes 1.5, 2.25) |
| `slr2b_B13_log_step` | log((F1/F2)^2) = 2 log(F1/F2) | K3 shift-charge step `dF2` |
| `slr2b_B14_segregation` | need <= share/F_b iff F_b <= share/need | W2 segregation |
| `slr2b_B15_beta_model` | HasDerivAt: d/dx (x - arctan x) = x^2/(1+x^2); r_c^2 x^2/(1+x^2) at x = r/r_c equals r^2/(1+(r/r_c)^2) | KA6 beta = 2/3 closed form |

Not certified: any number (the edges E1, E4, the FLD1 ratios, the Dt* cells, the growth ratios), the FLD1 run files,
the halo-model root finding, the growth ODE integration, and the physics.

## Compile

From `fable_independent_2026/lean_2026` (Lean `leanprover/lean4:v4.34.0-rc2`, the project's Mathlib, no build):
`lake env lean ../../closure_2026_11_20/SLR2b_key_level_keys/SLR2b.lean` (and `..._MUTATE.lean`), one at a time.

- `compile.txt`: `exit 0`, no error, no sorry, no warning.
- `compile_MUTATE.txt`: `exit 1`, 17 errors; every one of the 15 twin theorems has an error inside its own line range.

Lake printed only relative `../../` paths. The save step replaces any prefix up to and including `zimmerman-formula/`
with nothing; no such prefix occurred. No statement turned out false.

kappa = 1/2 FITTED; not theory closed.
