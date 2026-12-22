# SYN11B RESULT (blind lane): T1, T2, T4, T9 of the join

Spec `../FROZEN_CRITERIA_SYN11.md`. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

| test | canonical | alt |
|---|---|---|
| T1 modes | PASS (n 6, 8, 10; the shift's constraints and the tensor sign by hand) | PASS (same; the count does not depend on the footing) |
| T2 lapse | PASS (n 6, 8, 10) | PASS (n 6, 8, 10) |
| T4 growth | PASS (n 6, 8, 10) | PASS (n 6, 8, 10) |
| T9 wells | PASS (n 6, 8, 10) | PASS (n 6, 8, 10) |

## In plain words

On these four tests the join is a healthy action. The slicing condition removes the clock's extra wave: two gravitational waves and the two kinds of matter are left. The lapse has one regular
solution in the universe, the galaxy and the clusters. Structure grows as in the standard case to within about 1 per cent. **This is not a theory that passes the gates:** the spec's known faults stand, the law's
shape and range term are put in by hand, and five of the nine tests are not done here. No inconsistency was found in the join as written, so no change of the slicing condition is asked for.

## 1. Derivation

Notation of CANDIDATES.md, 1/(16 pi G) = 1, k = K/K0, s = xi k^(n-2) eta^2.

1. The range term shifts the momentum: p = -2K - (3n/2) xi K0 k^(n-1) eta^2. The condition holds p, not K, uniform. K(p, eta) is one to one for K > 0 and even n.
2. A.D eta puts D N in the action linearly, so N stays linear and H, E_eta, E_phi are three equations for eta, phi and N.
3. {S, S} = 0. Keeping S gives chi, and keeping chi fixes S's multiplier. Second class: p_N, p_eta, p_phi, H, E_eta, E_phi, S, chi = 8 per point. (22 - 6 - 8)/2 = 4 = 2 tensors + 2 dusts. Without S: 6, so 5.
4. The multiplier is not zero: it follows the rate of change of eta. So the rate of change of the metric is not exactly 2 N K_ij. This is consistent, of relative size eta, about 1e-5.
5. chi with N = e^eta u becomes **div(e^eta D u) = m2 e^eta u - s0**, m2 = -G/2 - Lambda + 4 pi G(rho + 3P) + (terms of the law, positive), s0 = -q'/2. For m2 > 0 the operator is self-adjoint and
   of one sign: one solution, positive, no zero mode. u is the cold matter's lapse.
6. chi and E_eta together: the cold density cancels at every point. What is left is div(N D phi) = N[4 pi G rho_b + (xi/2) K0^2 k^n eta + ...] - s0.
7. At fixed p the mass of eta is (xi/2) K0^2 k^n [1 - 6n^2 s/(4 + 3n(n-1)s)], positive iff **s < 4/(3n(n+1))**: 0.0317, 0.0185, 0.0121 for n = 6, 8, 10. In the form (n(n+1)/2) s < 2/3 this is the limit the spec
   attributes to SYN4; the derivation here is separate, but the value was known. Below the limit the well equation is the minimum of a convex energy: one solution, in any shape.
8. Tensors: p_T^2 - R3, positive, speed c. Dust kinetic energy: rho u^2/2 plus the square p_T^2 left by the shift, positive. (Both by hand.)

## 2. Numbers

**T1.** Lattice 7 x 7, all metric components, uneven field in two directions plus a uniform gradient, constraints solved to 1e-12: rank 390 of 392 for n = 6, 8, 10 (the missing pair is the free constant in phi);
4 modes per point. S dropped: 290, 5 modes. The smallest kept value is 5e-3 of the largest, against 1e-17 for the null ones. Plane waves: 9000 random backgrounds, always 4 roots; S dropped, always more.

**T2.** Uniform universe: eta today 5.6e-6 / 6.9e-6 / 8.4e-6 (canonical), 6.2e-6 / 7.6e-6 / 9.3e-6 (alt); s never above 8.3e-7. Wells, s as a share of the limit, n = 6 / 8 / 10:

| well | canonical | alt |
|---|---|---|
| galaxy z 0 | 0.0000 / 0.0000 / 0.0001 | 0.0000 / 0.0000 / 0.0001 |
| galaxy z 2.5 | 0.0001 / 0.0015 / 0.013 | 0.0001 / 0.0018 / 0.016 |
| cluster z 1 | 0.002 / 0.007 / 0.018 | 0.002 / 0.008 / 0.020 |
| cluster z 2.5 | 0.010 / 0.030 / 0.026 | 0.011 / 0.034 / 0.029 |
| cluster z 2.5, hardest variant | 0.013 / 0.056 / 0.16 | 0.014 / 0.064 / 0.18 |

One spherical solution each; lowest eigenvalue 0.99 to 1.00 of the uniform one, no sign change on the way up in mass; lapse mass term nowhere below its uniform value; N from 1 - 1.2e-4 to 1.
Margin: the limit is reached at 63 / 45 times the baryons at n = 8 and 11 / 9 times at n = 10 (canonical / alt), and not by 100 times at n = 6. Even past it one spherical solution remained.

**T4.** Web field derived here (rms linear pull, sigma8 0.811; baryon share), not taken from another lane. Excess over standard growth, per cent, n = 6 / 8 / 10:

| | canonical | alt |
|---|---|---|
| total, k 0.05, z 2 and today | 0.000; 0.10 / 0.07 / 0.05 | 0.001; 0.11 / 0.07 / 0.06 |
| total, k 0.2, z 2 | 0.007 / 0.001 / 0.000 | 0.008 / 0.001 / 0.000 |
| total, k 0.2, today | 1.25 / 0.84 / 0.64 | 1.39 / 0.92 / 0.70 |
| gas, k 3, z 3 | 1.36 / 0.05 / 0.002 | 1.50 / 0.05 / 0.002 |

A web field 3 times lower raises the largest to 1.38 / 1.53; 3 times higher lowers it.

**T9.** Growth never exceeds collapse with the full law (largest ratio 1.0000, any direction, k from 1/r up). The mass of eta stays positive: at worst 0.74 / 0.71 of its uniform value (n = 10, hardest variant).

**Known answers met:** GR with p = q 2 tensors + dust; {H, H} without a condition vanishes to 0.8 per cent (lattice error); dropping S adds a mode; reach 1.002 Mpc at every given xi; xi = 1e16 standard growth; ordinary dust collapse to 5e-5.
**Met only after a change of the check (DEPARTURES D1):** 4.76 / 5.40, here 4.55 / 5.15, first 9.17 / 11.73. All MUTATE runs change the word and exit 1.

## 3. Weak points

- Three first runs gave FAIL or a missed control and were traced to my checks (D1 to D3). They are kept on file.
- The momentum constraints are not in the lattice matrix; they are first class by covariance on the leaf (hand) and are solved in full in the plane-wave count.
- Wells are spherical, weak-field and at rest. No solution other than the one found is excluded by proof only below the limit; beyond it the evidence is spherical shooting.
- The bare law is used everywhere: W_Q's filter and inner cut are left out, in the count too. They could add terms to T1 and T2 at small lengths.
- T4 is linear, with an rms web field and a direction average; n = 6 today at k 0.2 is the closest to a line.
- In the cluster at z 2.5 the range term removes most of the law's pull at n = 8 and 10. That helps T9 and is not a success of the law.
- The limit in item 7, and SYN4's growth at n = 8 and 10, were disclosed in the spec before this work; the agreement (0.84 / 0.92 and 0.64 / 0.70) is not blind.

Files: `growth.py`, `growth_known.py`, `modes_lattice.py`, `modes_wave.py`, `wells.py`, `margin.py`, `common11b.py`, their `.out` and `_MUTATE.out`.
Termination line: SYN11B; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
