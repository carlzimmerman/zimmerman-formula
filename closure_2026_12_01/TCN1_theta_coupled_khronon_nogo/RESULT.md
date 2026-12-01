# TCN1 RESULT: Neon's no-go for theta-coupled khronon actions

Criteria: CRITERIA.md, committed alone as 71a828662f on origin (local id 150035420d; the criteria were cherry-picked onto origin/main). Amendments: AMENDMENTS.md, where A1 and A2 are both POST HOC.
This is a TEST lane and it adopts nothing. Rule 6 stays ADOPTED. kappa = 1/2 and 5.41 FITTED. Footings are never
pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10. The K(Q) sector is cold dark energy, a field.

## Words

| question | canonical | alt |
|---|---|---|
| Q1 Part A floor | FLOOR HOLDS WITH A CORRECTED STEP | FLOOR HOLDS WITH A CORRECTED STEP |
| Q2 Part B dispersion | DISPERSION CORRECTED | DISPERSION CORRECTED |
| Q3 tachyon (frozen reduced model) | THETA-COUPLED BRANCH ELIMINATED (TACHYON) [FRAGILE: POST HOC full FRW puts k = 0.1 h/Mpc at N = 8.35 < 10] | THETA-COUPLED BRANCH ELIMINATED (TACHYON) |
| Q4 beta = 0 (v3s structure) | V3S UNTOUCHED | V3S UNTOUCHED |
| Q5 alpha_a < 2 rescue | RESCUE FAILS | RESCUE FAILS |
| Overall (beta > 0 class) | CLASS CLOSED (theta-coupled, beta > 0) [FRAGILE at k = 0.1, as Q3] | CLASS CLOSED (theta-coupled, beta > 0) |

## Q1 Part A (tcn1_partA.py, .json, .out)

**The derivation re-done in sympy.**
- Pi_theta = -beta theta g(s), with g = f - s f'/2 (residual 0).
- mu = (beta/8) f'(s)/s (residual 0), so mu(0) = beta f''(0)/8, and mu(0) = 0 forces f''(0) = 0.
- d(1/g)/dx = (4 eps^2/beta) x^2 mu', with eps = a0/(3 c H) (residual 0).
- ds/dx is proportional to beta - 4 eps^2 [x^3 mu' - I(x)].
- So single-valuedness needs beta >= (4/9) C (a0/(c H0))^2, exactly as Neon stated.

**Proof that C >= 1/12.**
- Write J(x) = ∫_0^x t^2 mu' and h = x^3 mu' - J = x^2 (J/x)'.
- Assume h <= C. Then for x >= x0, J(x) <= x (x0^2/3 + C/x0) - C, and for x <= x0, J <= x^3/3 (this uses mu' <= 1).
- From mu(inf) = 1, 1 = 2 ∫_0^inf J/x^3 dx <= 4 x0/3 + C/x0^2 for every x0 > 0.
- Take x0 = 1/2: C >= 1/12.

What the proof uses:
- It uses only mu(0) = 0, mu' <= 1 and mu(inf) = 1. Concavity enters only through mu' <= mu'(0) = 1.
- Lean certifies the steps `bookkeeping`, `floor_from_bound`, `floor_general` and `monotone_condition`. The integral
  steps themselves are pen-and-paper and are not in Lean.

**mu_ext.** h = 2x^3/3 on x <= 1/2 and h = 1/12 exactly on x >= 1/2 (sympy and Lean `ext_low`, `ext_high`), so C = 1/12.
KA-A1 passes.

**C values.**

| mu | C | where the sup sits | concave |
|---|---|---|---|
| standard x/sqrt(1+x^2) | 0.21461 | x = 1.415 | yes |
| L3 x/w^{2/3} | 0.16005 = 1 - (2/3) 2^{1/3}, exact | x = 2^{1/3} | yes |
| simple x/(1+x) | infinite: h = 2 ln(1+x) - 3 + O(1/x) | | |

- The standard value matches Neon's 0.2146.
- **Corrected step (A2):** Neon's C(L3) = 1 is wrong.
- The simple-mu result means that **the record's own simple-mu law cannot be built in this class at any finite beta.**

**beta numbers.**

| footing | floor beta = (1/27)(a0/cH0)^2 | L3K1 beta = (4/9)(a0/cH0)^2 |
|---|---|---|
| canonical | 7.568e-4 | 9.081e-3 |
| alt | 1.105e-3 | 1.326e-2 |

- L3K1's beta is reproduced, but not through "C = 1". It comes from L3's own f = (1 + lambda^3 s^3)^{2/3} with
  lambda = 2/sqrt(beta), which forces beta = 4 eps^2.
- That beta sits 1/C = 6.25 times above the floor for the same mu: 1.453e-3 canonical, 2.123e-3 alt.

## Q2 Part B (tcn1_partB.py, .json, .out)

**Method.**
- Covariant computation: sqrt(-g)[R (Gamma-Gamma form) + alpha a^2 - (beta/2) theta^2 + K(Q)] to second order on
  Minkowski. Background K(1) = K'(1) = 0, general scalar metric (Phi, B, Psi, E), tau = t + pi.
- First-order pieces: delta Q = pidot - Phi, and delta theta = -3 Psidot - pi'' - B'' + Edot''. So the pre-read (1)
  holds: Neon's L2 drops the -3 Psidot.
- f enters only through theta^2 at this order, because f'(0) = 0 and f''(0) = 0.

**Result, the same in both gauges (Newtonian and unitary; KA-B3 passes):**

  omega^2 = beta k^2 [(2 - alpha_a) k^2 - K_2] / ((4 + 3 beta)(alpha_a k^2 + K_2))

- Neon's formula has (4 - 3 beta) in place of (4 + 3 beta). TW2 (delta theta without -3 Psidot) reproduces Neon's
  form exactly.
- The pi-eliminated kinetic coefficient is 2(4 + 3 beta)/beta > 0 for every beta > 0. So there is **no ghost bound
  at beta = 4/3**; Neon's bound is an artefact of the dropped term.
- **KA-B1 passes.** At K_2 = 0 the result equals BPS 2010 eq. (5.7) with lambda - 1 = beta/2:
  c_s^2 = beta(2 - alpha_a)/(alpha_a (4 + 3 beta)). The kinetic coefficient matches BPS (5.2)'s 2(3 lambda - 1)/(lambda - 1).
  BPS section 5.1 was read as text (pdftotext of arXiv:1007.3503v1); the rest of the paper was not read and is
  PROVISIONAL.

**The dust gradient term.** K'(Qbar) gives -K_2 c_s^2 (grad pi)^2, and this is derived. With it:

  omega^2 = 2 k^2 (2 K_2 c_s^2 + beta k^2) [(2 - alpha_a) k^2 - K_2] / ((K_2 + alpha_a k^2)(4 + 3 beta)(2 k^2 - 3 K_2 c_s^2))

**KA-B2 passes.** With alpha_a = 0 and beta = 0, it gives omega^2 = c_s^2 (2k^2 - K_2)/2 = c_s^2 k^2 - 4 pi G rho.

**Dust normalisation.**
- From the FRW background of the same action: rho_bracket = Q K' - K = K_2 (Q^2 - 1), and c_s^2 = (Q - 1)/Q.
- So K_2 = 3 H^2 Omega_DM (1 + 3 beta/4)/c_s^2.
- Neon's Gamma formula corresponds to half this K_2.

## Q3 Tachyon (tcn1_frw.py, tcn1_frw_full.py)

**(a)** At alpha_a = 2, beta > 0, K_2 > 0, every k > 0 is tachyonic (Lean `tachyon_alpha2`):
- Gamma^2 = beta k^2 K_2 / ((4 + 3 beta)(2k^2 + K_2)) at c_s -> 0;
- Gamma_max^2 = beta K_2/(2(4 + 3 beta)) = 3 beta Omega_DM (1 + 3 beta/4) H^2 / (2 (4 + 3 beta) c_s^2).

**(b) Gamma_max/H at z = 1100.** Inputs PROVISIONAL: Omega_DM = 0.636 (Planck-like), c_dust^2 = 1e-5.

| | canonical floor | alt floor | canonical L3K1 | alt L3K1 |
|---|---|---|---|---|
| this lane, k -> inf | 4.25 | 5.13 | 14.71 | 17.78 |
| Neon's formula on the same inputs | 3.00 | 3.63 | 10.44 | 12.64 |
| Neon's table | 3.04 | 3.67 | 10.56 | 12.78 |

The ratio between this lane and Neon's formula is about 1.41: a factor of 2 in K_2, with (4 - 3 beta) changed to (4 + 3 beta).

**(c) Frozen reduced FRW ODE** (quasi-Minkowski coefficients, Hubble friction, K_2 constant). N is the ln-growth of
Psi from z = 1100 to 0; runs are capped at 200.

| k (h/Mpc) | canonical floor | alt floor | canonical L3K1 | alt L3K1 |
|---|---|---|---|---|
| 0.1 | 10.12 | 12.38 | 39.2 | 48.0 |
| 1 | 121.8 | 148.3 | 200 by z = 4.1 | 200 by z = 6.3 |
| 10 | 200 by z = 24.5 | 200 by z = 32.2 | 200 by z = 110 | 200 by z = 130 |

By the frozen rule (N > 10 for every k at the floor beta), the word is ELIMINATED on both footings.

**K_2 window.**
- Keeping Gamma_max <= H0 today needs K_2 <= 1.06e4 H0^2 (canonical floor) or 7.2e3 H0^2 (alt floor), that is
  mu_K <= 0.016 / 0.014 per Mpc.
- With K_2 constant (K' proportional to a^-3), that forces c_s^2(z = 1100) >= 1.0e5 / 1.5e5, which is superluminal.
  **No window exists.**
- The record's v3s ceilings, theta-extended at the floor beta, give Gamma_max/H0 = 6.1 (canonical) / 7.4 (alt) at
  mu_K = 0.1 /Mpc, and 610 / 737 at 14.8 h/Mpc.

## Q4 beta = 0, the v3s structure

v3s's -2J(Y) has the a^2 coefficient 2 at Y -> 0, the same as alpha_a = 2. In this analysis:
- beta = 0 gives omega^2 = -K_2^2 c_s^2 k^2 / ((K_2 + 2k^2)(2k^2 - 3K_2 c_s^2)) (Lean `v3s_limit`).
- Sub-Jeans, this is a small negative omega^2 of order (4 pi G rho)^2/(c_s^2 k^2): the dust loses its sub-Jeans
  pressure support.
- Super-Jeans, omega^2 -> -4 pi G rho [1 + 9 H^2 Omega/(2k^2)].
- The maximal rate over Jeans is 0.9999 at z <= 10 and 1.016 at z = 1100. That 1.6 % excess sits at the
  quasi-static horizon edge (k^2 ~ 45 K_2 c_s^2), and the same factor 2k^2/(2k^2 - 3K_2 c_s^2) appears in GR + dust.
  It is a quasi-static horizon correction, not a v3s feature.
- No kinetic coefficient vanishes: T = 4(2k^2 - 3K_2 c_s^2)/(2K_2 c_s^2) > 0 sub-horizon, and alpha_a k^2 + K_2 > 0.
- The POST HOC full FRW (A1) agrees. At beta = 0, alpha_a = 2, zeta from z = 1100 to 3 is 0.9997 at k = 0.1, 0.973 at
  k = 1 and 0.478 at k = 10, against 0.9997 / 0.971 / -0.099 for GR + dust. There is no growth.

**Word: V3S UNTOUCHED.** The tachyon needs beta > 0, and v3s has beta = 0.

Not covered here: v3s's P covector and the switched gamma_L term, and v3s's own non-analytic J beyond quadratic order.

## Q5 alpha_a < 2 rescue

| | canonical floor | alt floor | canonical L3K1 | alt L3K1 |
|---|---|---|---|---|
| min band rate / H(1100), alpha_a in [0, 2) | 2.24 | 2.66 | 7.39 | 8.92 |
| band rate / H at delta = 0.02 (mu(0) = 0.01) | 3.87 | 4.68 | 13.4 | 16.2 |

- Getting the band rate to <= H needs delta = 2 - alpha_a of about 1.6e3 to 2.2e3. That is alpha_a ~ -1600 and
  mu(0) ~ 800: no MOND floor at all.
- Neon's "> 100" is understated, but it points the same way. **RESCUE FAILS.**

## Twins

- TW1 (decoupling, Phi = Psi = 0) gives omega^2 = beta k^4/(2(K_2 + alpha k^2)) > 0. It bites: it misses the tachyon.
- TW2 (no -3 Psidot) gives Neon's (4 - 3 beta). It bites.
- TW3 (K_2 -> -K_2) gives omega^2 > 0 for 2k^2 > K_2: the large-k tachyon is gone. It bites.

## Lean

- TCN1.lean: exit 0 (compile.txt). The only warning is an unused binder.
- TCN1_MUTATE.lean: 5 errors, exit 1 (compile_MUTATE.txt).
- Both were compiled in fable_independent_2026/lean_2026 with `lake env lean`.

## POST HOC (kept apart)

**A1, full FRW Newtonian gauge** (tcn1_frw_full.py). Covariant, with the tadpoles vanishing on shell. The
(Psidot, pidot) kinetic matrix is degenerate on shell, so one dynamical zeta = Psi + r(t) pi remains. The dust is all
of the matter, with no radiation. Known answer: GR + dust keeps zeta constant to 3e-4 at k = 0.1.

| k (h/Mpc) | canonical floor | alt floor | canonical L3K1 | alt L3K1 |
|---|---|---|---|---|
| 0.1 | 8.35 | 10.74 | 38.3 | 47.4 |
| 1 | 121.9 | 148.7 | 200 by z = 4.2 | 200 by z = 6.4 |
| 10 | 200 by z = 25.7 | 200 by z = 33.9 | 200 by z = 118 | 200 by z = 141 |

- The kinetic coefficient A stays > 0 in every beta > 0 run.
- On this reading, canonical floor k = 0.1 falls below the frozen line of 10. Hence the FRAGILE flag.
- Every k >= 1 h/Mpc row, on every reading, grows by e^120 or more. That is far past linear theory.

**A2.** C(L3) = 0.16005, not 1 (Q1).

## How this could be wrong

- **The whole tachyon conclusion rests on the PROVISIONAL c_dust^2 <= 1e-5 at z = 1100.** A warmer dust lowers K_2.
  The window check shows the K_2 that a stable universe today needs makes the dust superluminal at z = 1100. That
  check uses K_2 = const (quadratic K near Q = 1); a K(Q) with running K'' was not tried.
- **The quadratic action uses only f's expansion at a/theta -> 0.** The tachyon lives on the cosmic background.
  Inside galaxies (a/theta not small) the analysis says nothing.
- **The reduced FRW model carries an O(H) error.** It gives GR + dust a spurious 2.6 e-folds. The full-FRW
  integrator uses nested analytic derivatives and leaves out radiation. Its zeta reduction becomes singular in the
  Lambda era at beta = 0 (A crosses zero for GR + dust as well), so the beta = 0 rows stop at z = 3.
- **The degeneracy residual of the dropped pidot^2 term reaches 0.7-0.8 % at k = 0.1-1 (late times).** It is
  treated as zero.
- **BPS was read in section 5.1 only.** The sign map lambda - 1 = beta/2 follows L3K1.
- **Q4 covers v3s's khronon + K(Q) sector at linear order on FRW only.**
- **Register.** No kappa register row was added. L3K1, a test lane of the same kind, added none, and this lane
  touches no kappa route.
