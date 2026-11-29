# QSG4 Lean certificate (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`QSG4.lean` certifies algebra (closed forms, identities, inequalities the lane's numbers rest on), not physics, and no
number or label. `QSG4_MUTATE.lean` is its mutation twin: the same 19 theorems with one factor, sign, exponent or
inequality changed, so each must fail. Written after the lane; it edits no lane file.

## Theorems (19)

| theorem | certifies | used by |
|---|---|---|
| `qsg4_E1a_polytrope` | with rho0 = mu^2 (Q-1)/K and p = K rho0^2/(2 mu^2): (mu^2/2K)(Q^2-1) = rho0 + p and (mu^2/2K)(Q-1)^2 = p, so the K(Q) part is a Gamma = 2 polytrope | E1 (QX17 K5) |
| `qsg4_E1b_units` | K/(2 mu^2) = 2 pi G/mu^2 at K = 4 pi G; sqrt(2 pi/mu^2) = sqrt(2 pi)/mu (`units_mu`); pi sqrt(K_p/2 pi) = pi/mu at K_p = 2 pi/mu^2 (KA2 Newtonian radius) | E1, KA2 |
| `qsg4_E1c_inverse` | M_max(mu) = C c^2/(G mu) and mu_need(M) = C c^2/(G M) are inverse; mu_need(M) M = C c^2/G | E1 `Mmax`, `mu_need` |
| `qsg4_E1d_hole_needs` | M_max(mu) <= M iff mu >= C c^2/(G M) (the mu_K a hole of mass M needs) | E1 |
| `qsg4_E1e_window` | M_max(mu) in [M_lo, M_hi] iff mu in W = [C c^2/(G M_hi), C c^2/(G M_lo)] | E1 window W |
| `qsg4_E1f_no_horizon` | m <= C_s r with C_s < 1/2, or 2m <= (8/9) r (Buchdahl, KA3), gives 2m < r | E1/E2 compactness logic |
| `qsg4_E1g_host` | the share Omega_d/(Omega_d+Omega_b) of M_h reaches M_max iff M_h >= M_max (Omega_d+Omega_b)/Omega_d | E1 host mass |
| `qsg4_E1h_K1_floor` | M_seed >= M_lo, 0 < M_b <= M_b,max give f >= M_lo/M_b,max, so f M33 > lim when (M_lo/M_b,max) M33 > lim | K1 at W |
| `qsg4_E1i_nu` | g_N (1/2 + sqrt(1/4 + a0/g_N)) = (g_N + sqrt(g_N^2 + 4 g_N a0))/2 (`nu_simple` is the law's positive root) | E1 law-on core |
| `qsg4_E2a_flux_cap` | 0 <= a0 abs(E)/(a0 + abs(E)) < a0 for every real E (a0 > 0): the flux cap holds for any flow | E2 cap theorem |
| `qsg4_E2b_cap_monotone` | a0 x/(a0 + x) is nondecreasing in x >= 0 | E2 |
| `qsg4_E2c_gauss` | on a closed surface cut into finitely many patches, pointwise flux <= a0 gives (sum f_i A_i)/(4 pi G) <= a0 (sum A_i)/(4 pi G) | E2 Gauss step |
| `qsg4_E2d_sphere` | a0 (4 pi R^2)/(4 pi G) = a0 R^2/G; G (a0 R^2/G)/(R c^2) = a0 R/c^2 (cap compactness) | E2, D(R) |
| `qsg4_E2e_cap_at_RS` | cap at R_S = 2GM/c^2 equals M (4 G a0 M/c^4); it reaches M iff M >= c^4/(4 G a0) | KA4, E2 |
| `qsg4_E2f_sinking` | N (-log(1-eps)) >= 2 log(R_L/R_t) gives (1-eps)^N <= (R_t/R_L)^2 (amplitude after N passages <= R_t) | E2 sinking, KA7 |
| `qsg4_E3a_shock` | T_post(v) = a v^2 inverts v_shock(T) = sqrt(T/a), a = 3 mu m_p/(16 k) | E3 `T_post`, `v_shock_for` |
| `qsg4_E3b_trigger` | v_shock(T_req) <= dv iff T_req <= T_post(dv) | E3 trigger |
| `qsg4_E3c_ratio` | (dv/v_shock(T_req))^2 = T_post(dv)/T_req (the trigger ratio) | E3 best-row ratio |
| `qsg4_E3d_shape` | dv R4/(e r_b) >= v_trig iff e <= e_need = R4 dv/(r_b v_trig) | E3 shape factor |

Not certified: any number (m*, C_crit 0.214, the stable-branch 0.236, the window ends, the grid rows), the TOV
integration, the Press-Schechter densities, and the physics behind each closed form. `qsg4_E2c_gauss` is the finite-patch
form of Gauss's law, not the surface integral itself.

## Compile

From `fable_independent_2026/lean_2026` (Lean `leanprover/lean4:v4.34.0-rc2`, the project's Mathlib, no build):
`lake env lean ../../closure_2026_11_19/QSG4_fold_seed_escape_routes/QSG4.lean` (and `..._MUTATE.lean`), one at a time.

- `compile.txt`: `exit 0`, no error, no sorry, no warning.
- `compile_MUTATE.txt`: `exit 1`, 21 errors; every one of the 19 twin theorems has an error inside its own line range.

Lake printed only relative `../../` paths. The save step replaces any prefix up to and including `zimmerman-formula/`
with nothing; no such prefix occurred. No statement turned out false.

kappa = 1/2 FITTED; not theory closed.
