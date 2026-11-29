# OUT1 RESULT: is there an outlet in the action as written? (2026-11-28)

Scratch lane, untracked. Nothing committed, pushed or downloaded; no existing file edited. Criteria
`FROZEN_CRITERIA.md`, sha256 f7c263391120bafdc2d223465c56655b52b718ef3f9d6b795257426889087e9e, frozen
2026-11-29T03:16:03Z (UTC), after INVENTORY.md and before any script or number. Not blind. Amendments A1 and A2 are
POST HOC disclosures; no frozen word or line changed. Cold dark energy is a gravitating field component, never a
particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not theory
closed. Adopts nothing. This lane does not say the data favour the framework.

## 1. Words

| item | canonical | alt |
|---|---|---|
| **Lane** | **NO OUTLET IN THE ACTION AS WRITTEN** | **NO OUTLET IN THE ACTION AS WRITTEN** |
| (a) gamma_L F(Pi) sector and lambda's second flux | SHORT: R_p <= 1.2e-6, R_E <= 2.6e-8 (0 and 0 in the skin) | SHORT: R_p <= 1.4e-6, R_E <= 2.7e-8 |
| (b) quadrupole, spin, GW far field | SHORT: R_p <= 0.020 (quadrupole, generous), spin makes it worse; R_E <= 7e-18 | SHORT: R_p <= 0.016; R_E <= 6e-18 |
| (b3) momentum handed to the baryons | FAILS HEALTH (H8): reaction = 0.37-0.43 M_b extra mass at r_M vs 0.33; and no channel in the action | FAILS HEALTH: 0.37-0.43 vs 0.19 |
| (c1) tensor modes (c_T = c) | SHORT: 0 spherical; R_E <= 7e-18 | SHORT: <= 6e-18 |
| (c2) leaf (khronon) modes | SHORT: 0 out of the held region (no mode where Pi <= 0) | SHORT: 0 |
| (c3) dust acoustic branch, record's mu_K = 0 | SHORT: 0 | SHORT: 0 |
| (c3') dust pressure at the c_s it would need | FAILS HEALTH: needs c_s 533-1621 km/s, subsonic infall (Mach 0.27-0.40); H7 allows 16-26 km/s at R_k (A1) | FAILS HEALTH: 576-1756 vs 16-27 |
| KA1 (MSE1 F_T, Lambda, P_out), KA2 (MDF1 V/c), KA3 (sympy) | PASS (2e-11, 2e-16, residuals 0) | PASS |
| MUTATE MT1 (w -> s^2/2) / MT2 (lambda sign) / MT3 (gamma_L x 1e16) | BITES / BITES / BITES (grader returns OUTLET FOUND) | BITES / BITES / BITES |

Prior vs outcome: NO OUTLET was given 85 % before any number. (a) SHORT by more than 6 orders: it came out at 6-8
orders on R_p and about 8 on R_E (estimated 80 %). (b) and (c) SHORT as estimated. c3' FAILS HEALTH (estimated 60 %).

Grade lines (frozen): momentum M_need = (1 - 1/Lambda) F_T = 0.76-0.87 / 0.77-0.88 of F_T; energy E_need = P_out =
F_T v_k/2 = 1.9e34-8.1e36 W / 2.4e34-1.0e37 W; the energy must leave the held region.

## 2. What was derived (out1_derive.out; sympy, every residual 0)

- **L1, lambda.** The Euler-Lagrange equation of the P part of Eq. A, projected on n, gives
  lambda = (1 + gamma_L F') n.A + gamma_L n.dF'. With PAPER70's unprojected A_m = -d_m ln Q this is PAPER70's
  lambda = (1 + gamma_L F') n.d ln N + gamma_L n.dF' (residual 0). With the projected A (n.A = 0) it is
  lambda = gamma_L n.dF' only. So the brief's sentence is right for one off-shell writing and PAPER70's for the other.
  The gamma-independent piece (1 + gamma F') n.d ln N is a choice of writing (the two Lagrangians agree on n.P = 0);
  only gamma_L n.dF' is common to both.
- **L2, the P + F sector carries no energy flux in the clock's frame.** With PAPER70's lambda, n^m h^n_k T_mn
  vanishes identically for T^P, T^W and T^Q, separately, for ANY F, ANY front-crossing rate n.dF' and any n.d ln Q.
  This extends QX17B's static/ADM "momentum density vanishes on shell" to a moving front. The held region's clock
  stands, so this is also the lab frame there; in the falling region P = 0. The F sector can only exert stress where
  it sits. It cannot carry energy across any surface. KA: n n T equals PAPER70's E5 energy density (residual 0).
  MT2 (sign of gamma n.dF' flipped) leaves -2 gamma n.dF' P_k: it bites.
- **The skin.** At the edge r^2 P falls to 0, so Pi = div P < 0 (HRE1 RESULT.md:35). The adopted blend has F' = 0 for
  Pi <= 0 (BL3 bl3.py:32-37). In ACT2's 0.11 pc skin, F, F', lambda_gamma, the second flux and the gamma stress
  are all exactly 0, at any front speed. The record already had "gamma_L is off" there; the moving-front statement
  is new.
- **L3, dust branch.** For p(Q) = mu_K^2 (Q-1)^2/(2K): eps = mu_K^2 (Q^2-1)/(2K), c_s^2 = (Q-1)/Q (c = 1), and
  p/eps = (Q-1)/(Q+1).
- **L4, leaf mode.** omega^2 = Pi (K f + gamma_L F'' k^2) (SV2 README.md:57 at alpha = beta = lambda_kh = 0). The
  group speed rises from 0 at k -> 0 to sqrt(gamma_L F'' Pi) = Lstar sqrt(2 pi G Pi) as k -> oo. With Pi <= 0 and
  F'' = 0 (skin, falling region) there is no real propagating branch. The sign of omega^2 in a Pi < 0 layer lies
  outside SV2's background and is not graded.

## 3. Numbers per construct (out1_numbers.out; ranges over the six cells)

| quantity | canonical | alt | need / line |
|---|---|---|---|
| front speed V; V/c | 2.08-13.4 km/s; 6.95e-6 to 4.46e-5 (= MDF1) | same | - |
| stream speed v_k | 163-577 km/s | 171-605 km/s | - |
| (a) q = Pi/rho_DE at R_k | 296-1084 | 223-817 | (q >= 1: F = Pi^2/2) |
| (a) gamma_L Pi/c^2 at R_k | 3.6e-15 to 1.3e-14 | 4.4e-15 to 1.6e-14 | - |
| (a) gamma stress at the law face / T | 2.6e-8 to 1.1e-6 | 2.9e-8 to 1.2e-6 | 0.76-0.88 |
| (a) R_p (momentum) | 3.4e-8 to 1.2e-6 | 3.7e-8 to 1.4e-6 | >= 1 |
| (a) R_E (its work at the moving edge, counted as removed) | 1.3e-9 to 2.6e-8 | 1.3e-9 to 2.7e-8 | >= 1 |
| (a) gamma F / W | 5.4e-9 to 2.2e-7 | 6.0e-9 to 2.4e-7 | - |
| (a) second flux gamma n.dF' P/Q over Qdot_law | 3.9e-15 to 1.5e-14 | 4.8e-15 to 1.8e-14 | (charge, not energy) |
| (a) PAPER70's n.d ln N piece over Qdot_law (writing-dependent) | 6.2e-8 to 7.0e-7 | 6.8e-8 to 7.7e-7 | (charge, not energy) |
| (b1) quadrupole share, eps2 = 5 (0.3/x_k)^2 | 9.4e-4 to 7.6e-3 | 7.8e-4 to 6.3e-3 | - |
| (b1) R_p = eps2 x 2.11 T / need (first order; its angle average is 0) | 2.4e-3 to 2.0e-2 | 1.9e-3 to 1.6e-2 | >= 1 |
| (b2) spin, v_t/v_k = 0.1: change in supply / need | -7.5e-4 to -1.6e-3 | -7.1e-4 to -1.5e-3 | (wrong sign) |
| (b2) extra tangential momentum to dispose, / F_T | 0.013-0.024 | 0.012-0.023 | (adds to the deficit) |
| (b3) reaction on baryons as extra mass at r_M | 0.37-0.43 M_b | 0.37-0.43 M_b | H8 <= 0.33 / 0.19 |
| (b4 = c1) P_GW upper bound | 3.4e12 to 5.9e19 W | 3.7e12 to 6.4e19 W | P_out 1.9e34-1.0e37 W |
| (b4 = c1) R_E; R_p | <= 7.2e-18; <= 8.7e-21 | <= 6.2e-18; <= 7.7e-21 | >= 1 |
| (c2) leaf max group speed c_L at R_k | 0.018-0.035 km/s | 0.020-0.038 km/s | - |
| (c2) crossing time R_k / c_L | 940 to 11,600 Gyr | 850 to 10,400 Gyr | - |
| (c2) gap omega_0 = sqrt(4 pi G Pi) | 1.2-2.3 per Gyr | 1.3-2.4 per Gyr | - |
| (c3') c_s needed for dust pressure to supply M_need | 533-1621 km/s | 576-1756 km/s | - |
| (c3') Q - 1 needed at R_k; infall Mach number | 3.2e-6 to 2.9e-5; 0.27-0.40 | 3.7e-6 to 3.4e-5; 0.27-0.39 | cold infall: Mach >> 1 |
| (c3') c_s allowed at R_k by H7 / H6, one constant mu_K (A1) | 16-26 / 2600-4400 km/s | 16-27 / 2700-4500 km/s | - |

## 4. Said plainly

- **(a) The screening sector is not an outlet.** It switches off exactly in the edge skin, because Pi < 0 there. It
  carries no energy flux anywhere, at any front speed (L2). On the law side of R_k its stress is about 1e-6 of the
  edge tension at most. lambda's second flux moves charge, not energy-momentum, and is 1e-14 of the law's growth
  (7e-7 for the writing-dependent piece). Measured against the gap: about six orders short on momentum and eight on
  energy, cell by cell, both footings.
- **(b) Going non-spherical does not open the door.**
  - A baryonic quadrupole changes the edge's local balance at first order by at most 2 % of the deficit (generous
    bound), and its angle average is zero at first order.
  - Spin takes radial supply away and adds tangential momentum the standing clock must also shed.
  - The action gives one channel to the baryons, gravity. By the shell theorem its monopole on the interior is zero,
    and on the skin it pulls inward, the wrong sign (HRE1: -2.03 to -2.11 T).
  - If the momentum were handed to the baryons anyway, their reaction equals 0.37-0.43 M_b of extra mass at r_M.
    That breaks H8 in every cell (0.33 / 0.19).
  - Gravitational radiation to the far field is 1e-17 of P_out at most.
- **(c) The clock's own modes cannot carry the energy out.**
  - Tensor modes: zero in spherical symmetry, 1e-17 of the need otherwise.
  - The leaf mode exists only where Pi > 0, which is the held interior. Its group speed is at most 0.02-0.04 km/s
    at R_k, so crossing R_k takes 1e3 to 1e4 Gyr. It has no propagating branch in the skin or in the falling dust.
    Any front energy put into it stays in the held region as held motion. That is PMX1's f_osc problem, not an
    outlet.
  - There is also a sign conflict for any wave outlet. Waves sent outward remove energy but push the edge inward,
    the wrong sign. Waves sent inward push it outward but leave their energy inside.
  - The dust branch has c_s^2 = c^2 (Q-1)/Q. At the record's mu_K = 0 in galaxies it has no pressure and no
    waves. As a momentum source (dust pressure on the edge) it would need c_s = 533-1756 km/s at R_k. Then the
    infall would be subsonic (Mach 0.27-0.40). That is not the cold delivery rule 3 needs, and under one constant
    mu_K it breaks H7 by a factor of about 30-70.
- **RAD1 covered something else.** RAD1 (and STP1 at c_psi = c) tested an ADDED scalar psi, sourced through W or the
  clock's pressure. It did not test the clock's own tensor, leaf or dust branches, the gamma_L sector, or lambda.
  Those are what this lane adds. All of them are short.
- **What is left of H8's door.** In the action as written, energy can leave a held halo only through three channels:
  advection with the dust (already in the shell harness), Newtonian gravity (already in the harness), and the modes
  above (short by six or more orders, or unhealthy). An outlet would need a term not in Eq. A, which is outside this
  lane's word.

## 5. Limits

- Newtonian order plus the gamma_L terms. No full post-Newtonian or relativistic moving-front solution was solved; the
  1PN-size pieces (n.d ln N ~ g V/c^2) were bounded, not solved.
- The gamma stress was evaluated on the static law face at R_k, and the leaf dispersion around a Pi > 0 background
  (SV2, WKB). A thin skin is not WKB, so the skin is graded by F' = 0, which is exact.
- (b) uses order-of-magnitude bounds: eps2 = 5 (0.3/x_k)^2, v_t/v_k = 0.1, and P_GW with timescale R_k/v_k. Each is
  chosen generous. No 3D run was made.
- H8 is applied as an equivalent extra mass at r_M (frozen). H6 / H7 are carried to R_k by one constant mu_K (A1,
  POST HOC). A keyed mu_K would need a closed key.
- KA1 / KA2 use the same model as MSE1 / MDF1 (A2). They check units and arithmetic, not the model.
- Scope of the word: the action as written. It says nothing about terms not in Eq. A. kappa = 1/2 FITTED; not
  theory closed.

## 6. Compute and files

Total CPU about 2 s (sympy 0.5 s x 2; numbers 0.2 s x 3), one process at a time, nice 19, < 0.2 GB. Files:
INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, out1_derive.py (.out/.json; MT2:
out1_derive_MT2.out/.json), out1_numbers.py (.out/.json; MT1: out1_numbers_MT1.out/.json; MT3:
out1_numbers_MT3.out/.json), time_derive.txt, time_numbers.txt, run_commands.txt.
