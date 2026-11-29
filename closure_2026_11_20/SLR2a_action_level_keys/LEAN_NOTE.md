# SLR2a Lean certificate (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`SLR2a.lean` certifies algebra (closed forms, identities, inequalities the lane's numbers rest on), not physics, and no
number or label. `SLR2a_MUTATE.lean` is its mutation twin: the same 19 theorems with one factor, sign, exponent or
inequality changed, so each must fail. Written after the lane; it edits no lane file. (RESULT.md says "No Lean (a
screen, not a deposit)"; this certificate is added for the deposit.)

## Theorems (19)

F3C is S(u) = exp(-max(u, 0)^3); on u > 0 it is the literal F3, exp(-u^3).

| theorem | certifies | used by |
|---|---|---|
| `slr2a_T1_gate_basic` | 0 < S <= 1 and S = 1 for u <= 0 (S(0) = 1; flat on Pi <= 0) | K5-C, H1-H3 by construction |
| `slr2a_T2_gate_monotone` | S is nonincreasing | K5 gate class |
| `slr2a_T3_derivs` | HasDerivAt: S' = -3 u^2 S and S'' = (9 u^4 - 6 u) S for exp(-u^3) | `gate('F3')` lSp, lSpp |
| `slr2a_T4_band` | for u > 0: S'' >= 0 iff u^3 >= 2/3, and S'' < 0 iff u^3 < 2/3 (the convex band starts at u^3 = 2/3) | band, coercive crossing |
| `slr2a_T5_inverse_bound` | 1/S <= exp(u0^3) for 0 <= u <= u0 (the lane's bound is the instance u0 = 0.874; the decimal is not certified) | dust-branch bound |
| `slr2a_T6_L1_L3` | S S'' - 2 S'^2 = -S^2 (9u^4 + 6u) < 0 for F3 (u > 0) and -S^2 < 0 for exp(-u) (L1); = 0 for P1 = 1/(1+u); = s^6/4 > 0 for PH, s = (1+u)^(-1/2) (L3) | checks L1, L3 |
| `slr2a_T7_L2` | the quotient-rule form of (1/S)'' equals (2 S'^2 - S S'')/S^3 | check L2 |
| `slr2a_T8_L2_origin` | at S(0) = 1, (1/S)''(0) <= 0 forces S''(0) >= 2 S'(0)^2, and S'(0) < 0 then forces S''(0) > 0 | check L2 (origin) |
| `slr2a_T9_cp02_coercive` | C > 0: D = C eps^2 S'' - gamma < 0 iff (2 C eps)^2 S'' < 4 C gamma, i.e. R^2 S'' < m^2 with R = 2 C eps, m^2 = 4 C gamma | `healthy` (noncoer), KA5 |
| `slr2a_T10_A_infinity` | for D > 0: 2 C q^2 S - c^2/D > 0 iff 2 c^2 < q^2 S (R^2 S'' - m^2) | `healthy` (A_infinity test) |
| `slr2a_T11_coercive_line` | S'' <= S''_max and 0 <= R < m/sqrt(S''_max) give R^2 S'' < m^2 (the coercive-line inequality) | edge crossing, F3C pass |
| `slr2a_T12_frw_pole` | xi >= K (1+z_max)^3/A gives A xi/(1+z)^3 >= K for 0 <= z <= z_max (A = mu sqrt(2/S''(0))) | H12-FRW threshold, KA7 |
| `slr2a_T13_H5_bound` | k^2/(mu^2 + beta k^2) <= k^2/mu^2 for beta >= 0 | A2 H5 bound |
| `slr2a_T14_w_monotone` | w = x/(1+x) is nondecreasing in x >= 0 | K1 W1, H2 |
| `slr2a_T15_x14_window` | B (mu0/mu)^2 >= b iff mu <= mu0 sqrt(B/b) | K1(b) window top |
| `slr2a_T16_fair_share` | need <= share/F_b iff F_b <= share/need | K1 W2 charge ceiling |
| `slr2a_T17_streams` | N_s a0 (2GM/c^2)^2/G >= M iff N_s >= c^4/(4 G M a0) | K1(a2) W3 stream count |
| `slr2a_T18_phantom` | x^2 (g - g_N)/a0 = sqrt(1/4 + x^2) - 1/2 with g_N = a0/x^2 and g the law's positive root | `halo`, KA6, A1 |
| `slr2a_T19_offsets` | (eps_bg (1+delta) + d)/eps_bg = (1+delta) + 2 mu^2 d/I0 at eps_bg = I0/(2 mu^2); K rho/c^2/(I0/2) = rho/rho_d0 at K = 4 pi G, rho_d0 = I0 c^2/(8 pi G) | `screen` logR, `rho_over_rhod0` |

Not certified: any number (the xi windows, m = 193 / 204, max S'' of F3, the K1 turnaround bound 1.121 / 1.584, the
gaps), the K1 shell integrator, the blend stiffness tables, and the physics (CP02's coefficients applied pointwise is
the lane's disclosed extension; it is taken as given here).

## Compile

From `fable_independent_2026/lean_2026` (Lean `leanprover/lean4:v4.34.0-rc2`, the project's Mathlib, no build):
`lake env lean ../../closure_2026_11_20/SLR2a_action_level_keys/SLR2a.lean` (and `..._MUTATE.lean`), one at a time.

- `compile.txt`: `exit 0`, no error, no sorry, no warning.
- `compile_MUTATE.txt`: `exit 1`, 22 errors; every one of the 19 twin theorems has an error inside its own line range.

Lake printed only relative `../../` paths. The save step replaces any prefix up to and including `zimmerman-formula/`
with nothing; no such prefix occurred. No statement turned out false.

kappa = 1/2 FITTED; not theory closed.
