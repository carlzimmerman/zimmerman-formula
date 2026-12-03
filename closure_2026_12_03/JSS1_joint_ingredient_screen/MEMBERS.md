# JSS1 members: the equation sets and the derivations behind each word

Written after `FROZEN_CRITERIA.md` was committed and before any member was graded; the grades are in `RESULT.md`.
kappa = 1/2 and 5.41 FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Rule 6 and P9
stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. Candidates are never results.
Adopts nothing. Checks: `jss1_screen.py` (output `jss1_screen.out`, line numbers below as `out:N`); wrong twin
`jss1_screen_MUTATE.out` (five planted errors, all bite).

## 0. The carrier: form B's action at P9, and the identity this lane adds

Form B in Legendre form (v3s with the Pi^6 blend; `closure_2026_11_07/FINAL_THEORY_2026_11_07.md:15-25`, written
this way in `closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/FROZEN_CRITERIA.md:13-16`):

    L_B / sqrt(-g) = [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2] / (4K) + P^m A_m - W(K|P|) - gamma_L F(Pi) + lambda_P u^m P_m + L_matter
    u_m = -d_m tau / Q,  Q^2 = -g^{mn} d_m tau d_n tau,  A_m = u^n nabla_n u_m,  Pi = D_m P^m,
    F = the Pi^6 blend (b = rho_DE),  gamma_L = K L*^2 / 2,  mu_K = 1e9 per Mpc (P9, decision 2026-12-03d)

Field equations used by the screen:

- (E_tau) nabla_m J^m = 0, J^m = N u^m + (non-advective gamma_L and lambda_P parts, about 1e-14 of the law's growth,
  `closure_2026_11_28/OUT1_outlet_in_the_action/RESULT.md:87-88`), with N = n_K + Pi_ph and n_K = mu_K^2 (Q - 1) / K.
  The phantom is part of the clock's conserved charge (H1). Re-derived here in FLH1's reduced 1D form: the clock
  equation is the continuity equation of rho + P_x (`out:1`).
- (E_P) A_m = K W'(K|P|) P_m / |P| + gamma_L terms: the law where the clock stands.
- (E_g) Einstein's equations with the phantom in the source; weak field: Laplacian Phi = 4 pi G (rho_b + rho_K + rho_ph).
- Reduced 1D Lagrangian (FLH1 `flh1_derive.py:59-70`, with the finite-stiffness dust term added here):
  L = -rho S - K rho^2 / (2 mu^2) + P d_x S - W(P) - Phi_x^2 / (8 pi G) - rho_b Phi, S = theta_t + theta_x^2/2 + Phi.

**The LOCK identity (new here, exact).** For a clock, A_m = -h_m^n d_n ln Q (checked covariantly in 1+1 with a general
diagonal metric and clock, residual 2.7e-16 at 40 random points, `out:3`). With n_K = mu_K^2 (Q - 1) / K this reads

    A_m = -h_m^n d_n ln(1 + K n_K / mu_K^2)            (reduced form: A = -(K / mu^2) d_x rho, out:5)

So on the dust's own clock, the law is on exactly where the cold density has a spatial gradient: a dust-free region has
A = 0, so no law. At small mu the needed density is negligible; at P9 it is not. A standing clock holds the
hydrostatic density mu^2 (Phi_ref - Phi) / (4 pi G) (FLH1 L5, `FLH1 RESULT.md:94-96`). For a flat 200 km/s curve with
the zero point at 2r, that is (mu r)^2 ln 2 times the law's own density: 6.9e11 at 1 kpc, 6.9e13 at 10 kpc, 6.9e15 at
100 kpc (`out:6-8`). This is a scale, not a solution. The configuration is Jeans-unstable above 1,296 AU (`out:14`;
`closure_2026_12_03/FBR1_form_b_rows_at_p9/DEPARTURES.md:21-28`). It is JCL1's result 2 ("one length",
`closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:75`) written as an identity of the clock.

**Two numbers every member meets.**
- Delivery: the clock's own flow puts D_3 = 0.0095-0.0681 (canonical) / 0.0086-0.0616 (alt) of the law's charge
  inside R_3 (S-seed; `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md:29-37`). It never exceeds
  0.069 / 0.062 in any output (`:40`), and 2-12 % with the cosmological seed (`:16-18`). CSD1's line for delivered
  is |log10 D| <= 0.10 (`:8`).
- Keep-out by pressure: FLH1's caps on a constant stiffness are 2.80-21.46 (canonical) / 2.22-16.98 (alt) per Mpc
  (`FLH1 RESULT.md:87`). P9 is +7.67 to +8.55 / +7.77 to +8.65 dex above them (`out:15-16`).

## C0 (calibration): form B, no ingredient

- Equations: section 0.
- N1: the law's source is the clock's conserved charge (H1, `out:1`; JCL1 result 1, `JOINT_CLOSURE_STATEMENT.md:73`).
  The flow delivers 1-7 % of it (CSD1). The charge is not delivered: **FAILS AT N1**. The word does not depend on mu_K
  (`closure_2026_12_03/FBR1_form_b_rows_at_p9/G0B_AT_P9.md:12`).
- Not graded, past the stop: N2 also fails at P9 (`G0B_AT_P9.md:13`; LOCK).

## C1 (calibration): AEK1's member C_u+

- Action: FLH1's C_u, with the law's Legendre term P^m a_m[u] moved onto an independent unit timelike vector u,
  plus Einstein-aether kinetic terms: C_u - (1/(4K)) [c1 nabla_a u_b nabla^a u^b + c2 (nabla_a u^a)^2
  + c3 nabla_a u_b nabla^b u^a - c4 a_a a^a] (`closure_2026_11_28/AEK1_aether_kinetic_law_frame/FROZEN_CRITERIA.md:12`;
  `FLH1 RESULT.md:46-49, 68-70`; `AEK1 RESULT.md:26-36`).
- Equations: u's equation dP/dt = (c123 c^2 / 8 pi G) grad(div v), not homogeneous in P, so the law switches on from
  FRW (`AEK1 RESULT.md:26-27`). The law's own term sits at the spin-0 pole, so c14 = 0 is forced (`:33`).
- N1: the source exists, but as frozen the frame's centre folds before its front reaches R_k in 12 of 12 cells
  (`JOINT_CLOSURE_STATEMENT.md:30, 50-51`; `AEK1 RESULT.md:34-36`). The fold is the frame's own dynamics and does not
  depend on mu_K (`G0B_AT_P9.md:17`). The law is not delivered to R_k: **FAILS AT N1.**
- Not graded, past the stop: post hoc, with the core held, N2 fails. The key that keeps the cold part out gives
  negative inertia (`JOINT_CLOSURE_STATEMENT.md:30, 61-62`; `AEK1 RESULT.md:18`).

## I1: a constraint (Lagrange-multiplier) field

### I1a: mimetic multiplier, forcing the dust out of the clock

    + sqrt(-g) lambda (Q^2 - 1)
    E_lambda: Q = 1.   E_tau: nabla_m[(2 lambda Q + n_K + Pi_ph) u^m] = 0, so n_K = 0 and lambda is a pressureless density.

- Derivation: Q = 1 gives A_m = -h_m^n d_n ln Q = 0 identically (`out:3`; reduced, `out:4`). Then Y = 0, and E_P gives
  W'(K|P|) = 0, so P = 0 and Pi_ph = 0.
- N1: the law has no source anywhere. **FAILS AT N1.**
- What it shows: forcing the cold part out of the clock turns the law off. That is the LOCK identity. The multiplier
  itself becomes a cold pressureless component (the mimetic dust), so the cold part has not gone anywhere.

### I1b: the counted-once multiplier ("a halo is made of the charge its region brought")

    + sqrt(-g) lambda nabla_m J^m      (= -sqrt(-g) J^m d_m lambda + a total derivative)
    E_lambda: nabla_m J^m = 0                         (form B's E_tau, redundant)
    E_tau:    nabla_m[J^m + (dJ^n / d(d_m tau)) d_n lambda] = 0  ->  nabla_m[(dJ^n / d(d_m tau)) d_n lambda] = 0
    E_P, E_g, E_rho: form B's, plus terms linear in the derivatives of lambda

- Derivation (`out:9`): in each of the theta, P, Phi and rho equations the new terms are linear in lambda and vanish
  for lambda = const. The lambda equation is the clock's own continuity equation.
- For the dust part, J^m = n(Q) u^m gives dJ^m / d(d_k tau) = -(n/Q) h^{mk} + n' u^m u^k. So lambda obeys a linear
  homogeneous wave equation at the dust's sound speed, c_s^2 = n / (Q n') = (Q - 1)/Q.
- FRW start: d lambda = 0, so lambda stays constant (uniqueness for a linear hyperbolic equation; well-posedness is
  assumed from the symbol and not checked further). The solutions are form B's. Primordial gradients in lambda would be
  new initial data, an advected second carrier (H11, `JOINT_CLOSURE_STATEMENT.md:39`).
- N1: the delivery is form B's, 1-7 %. **FAILS AT N1.** A constraint that repeats conservation cannot bring charge in.

## I2: a second clock (a second foliation field sigma)

### I2a: the law on a second clock with no charge of its own

    L = L_B with P^m A_m[tau] replaced by P^m A_m[sigma], P orthogonal to u_sigma, u_sigma = -d sigma / Q_sigma, no K term for sigma
    E_sigma: nabla_m(Pi_ph u_sigma^m) = 0 (+ the non-advective gamma_L flux)    E_tau: nabla_m(n_K u_tau^m) = 0

- Derivation (`out:10`): sigma's equation is the continuity equation of P_x alone: sigma's conserved charge is the
  phantom (FLH1's L2 applied to sigma, since sigma's acceleration is also a gradient). The clock tau keeps dust only.
- On FRW, P = 0, so the charge is zero everywhere. A density that is advected and starts at zero stays zero (the
  upwind demonstration in `out:10` is trivial by construction; the content is uniqueness for linear transport). So
  Pi_ph = 0 for all time: no law. This is FLH1's L4 wall (`FLH1 RESULT.md:61-67`) on a scalar clock.
- N1: the source is a conserved charge that the universe does not carry. **FAILS AT N1.** A primordial sigma charge
  would be an advected second carrier (H11).

### I2b: the law on a second clock that carries its own cold share

    I2a + 2 mu_sigma^2 (Q_sigma - 1)^2 / (4K), share X_sigma, with X_tau + X_sigma = 5.41 (FITTED)
    E_sigma: nabla_m[(n_sigma + Pi_ph) u_sigma^m] = 0

- Derivation (`out:11`): this is form B's H1 moved to sigma.
- N1: the law's source is sigma's charge, which sigma's cold flow delivers. That is the same infall as form B's, carrying
  a part of the share: at most D_3 X_sigma / 5.41 <= 0.069 / 0.062. **FAILS AT N1.** It is also a second carrier
  (H11, closed: `JOINT_CLOSURE_STATEMENT.md:39`).

### I2c: an exchange between the falling clock and the standing clock (rule 6 written as a reaction)

    I2b + sqrt(-g) [-V(tau - sigma)],  V(0) = V'(0) = 0, V'' > 0
    E_tau:   nabla_m(n_K u_tau^m) = -V'(tau - sigma)      E_sigma: nabla_m[(n_sigma + Pi_ph) u_sigma^m] = +V'(tau - sigma)
    (signs up to the orientation of the currents)

- Derivation (`out:12`): the sum of the two clock equations is the continuity equation of the total charge. Neither
  clock's own charge is conserved. The exchange is local.
- Inside a galaxy sigma stands (u_sigma static), so sigma's charge does not move in. The only charge entering R_3 is the
  cold flow's, and converting it only relabels it. The law's charge inside R_3 is at most the delivery: 1-7 % (S-seed),
  2-12 % (S-cos). **FAILS AT N1.**
- Not graded, past the stop: the conversion stops falling dust. It must therefore dispose of the infall energy (N4).
  The action has no outlet (`OUT1 RESULT.md:39`), and V adds none.

## I3: a boundary or junction term at the caustic surface R_3

### I3a: a charge-conserving junction brane at Sigma_3

    S_Sigma = Int_Sigma d^3 xi sqrt(-h) [ -sigma_0 + chi (n_m J_K^m |outside - n_m J_ph^m |inside) ],  Sigma placed at R_3 (imposed)
    Israel:  [K_ab - h_ab K] = -8 pi G S_ab,  S_ab = -sigma_0 h_ab
    charge:  n_m J^m continuous across Sigma; chi: dust flux in = phantom flux out

- Derivation: counted once, the charge inside Sigma_3 at any time is the time integral of the flux through Sigma_3.
  That is the cold flow's delivery, D_3 <= 0.069 / 0.062 (CSD1).
- Also: Sigma_3's position is not a functional of a single-valued clock. "A single-valued label field passes a crossing
  only through infinite density, i.e. the fold itself" (`CKC1 RESULT.md:15`). So R_3 enters as a rule.
- N1: the charge is not delivered. **FAILS AT N1.**

### I3b: a charge-creating junction (a surface source)

    S_Sigma = Int_Sigma d^3 xi sqrt(-h) [ -sigma_0 + s tau ],  s a constant of the action (it breaks tau -> tau + c on Sigma only)
    E_tau: nabla_m J^m = s delta_Sigma   (charge made at rate s per unit area per unit clock time)

- Stated estimate (`out:19-20`). The created charge scales as s R_3^2 t. The law's demand inside R_3 scales as
  sqrt(G M_b a0) R_3 / G. So at a fixed epoch their ratio goes as R_3 / sqrt(M_b), which is M_b^(-1/6) with a Newtonian
  turnaround (R_3 ~ M_b^(1/3)) and M_b^(-1/4) with a deep-law one (R_3 ~ M_b^(1/4)).
- Over log M_b 8 to 11.5 the ratio spreads by 0.58-0.88 dex. The best single s leaves +-0.29 to +-0.44 dex, against
  CSD1's 0.10.
- N1: one action constant does not deliver the law's charge at every mass. **FAILS AT N1.** This is also door H2,
  closed (`JOINT_CLOSURE_STATEMENT.md:31`). The surface energy -s tau grows without bound, which is not computed here.

## I4: a non-local kernel in the source of the law

### I4a: an integral (Poisson-kernel) source, the law taken off the clock (QUMOND-type)

    replace P^m A_m - W(K|P|) - gamma_L F(Pi) by the bi-potential weak-field term
      -[2 grad Phi . grad Phi_N - a0^2 Q_nu(|grad Phi_N|^2 / a0^2)] / (8 pi G) - (rho_b + rho_K) Phi
    equivalently  Phi_N(x) = -G Int (rho_b + rho_K)(x') / |x - x'| d^3x'   (the kernel),
                  Laplacian Phi = div[ nu(|grad Phi_N| / a0) grad Phi_N ],  nu from g^2 / (a0 + g) = g_N
    the clock keeps [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2] / (4K) only:  E_tau: nabla_m(n_K u^m) = 0

- Derivation (`out:13`): the clock's equation is dust continuity only. Varying Phi gives
  Phi_N'' = 4 pi G (rho_b + rho), so the law's source is the matter, through the kernel. It is not a conserved charge,
  and it switches on with any density gradient.
- N1: the law gets its source without the clock's charge. **N1 met.**
- N2: the kernel does not touch the clock, so the Jeans wavenumber is still mu_K (`out:2`). At P9 that makes the cold
  part pressureless above 1,296 AU (`out:14`). Nothing converts it or keeps it out.
  - The dust-like cold part fails the SPARC-shape line in 12 of 12 cells: s_k 0.780-1.704 (canonical) / 0.708-1.539
    (alt), against 0.345 / 0.215 (`FLH1 RESULT.md:81`).
  - A free, unconserved phantom pulls it in harder: 0.66-1.11 of the demand, post hoc (`FLH1 RESULT.md:39-42, 82`).
  - The only keep-out is pressure, which would need mu_K 7.7-8.7 dex below P9 (`out:15-16`).
  - **FAILS AT N2.** This is JCL1's "dropping H1" branch (`JOINT_CLOSURE_STATEMENT.md:89-90`), with the source supplied.
- Scope: weak-field form only. No covariant completion is written. Its G0 is outside this screen, and completions of a
  bare kernel are graded in ARA3 (`closure_2026_12_03/ARA3_action_search_all_gates/RESULT.md`).

### I4b: a retarded conversion kernel that conserves charge (effective field equations)

    d_t rho_K + div(rho_K v) = -Gamma,  Gamma = rho_K Theta_law / t_c        (dust converted where the law stands)
    d_t Pi_ph(x, t) = Int dt' G_ret(t - t') Gamma(x, t'),  Int G_ret = 1        (counted once, with a delay)

- There is no local action: a retarded kernel is not symmetric. These are effective equations.
- N1: the phantom inside R_3 is at most the cold charge that arrived, D_3 <= 0.069 / 0.062. **FAILS AT N1.**

### I4c: the same kernel with a constant gain g_c > 1 (charge made in proportion to the charge that arrived)

    as I4b with Int G_ret = g_c, a constant

- Check (`out:17-18`). The gain needed per cell is 1 / D_3: 14.7-105.3 (canonical) / 16.2-116.3 (alt), a spread of
  0.86 dex. The best single g_c (39.3 / 43.4) leaves +-0.43 dex, against CSD1's 0.10.
- N1: **FAILS AT N1.** This is also door H2.

## Wrong twin (`jss1_screen.py --mutate`, `jss1_screen_MUTATE.out`)

| twin | planted error | effect |
|---|---|---|
| MT1 | projector dropped from the clock identity | residual 0.215: FAIL |
| MT2 | sigma's charge seeded non-zero | it does not stay zero: FAIL |
| MT3 | the law put back on the clock in I4a | the clock equation is no longer dust only: FAIL |
| MT4 | exchange potential on theta alone | total charge no longer conserved: FAIL |
| MT5 | wrong power of mu in the LOCK | the lock identity fails |

Every twin bites, and the twin run prints ALL DERIVATIONS: FAIL.
