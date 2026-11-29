# SLP1 FROZEN CRITERIA: a dust stiffness keyed on the relative slip of the two frames (2026-11-29)

Theory lane, TEST, not blind. Written before any script and before any number of this lane. Brief: an outside model's
"Path 3" (pasted by the owner 2026-11-29): in the H1-dropped two-frame family of AEK1 (law frame u^m carries the a0 law;
the conserved cold clock tau with normal n^m carries the cold dust), key the dust stiffness on the FRW-vanishing slip
gamma_rel = -g_mn u^m n^n (and/or the frame vorticity omega_mn omega^mn), compute the linear kinetic and gradient
Hessians around FRW and around a standing-frame galaxy background, both footings, and say whether any key keeps the cold
dust below 0.345 / 0.215 of the phantom without a ghost or an SKV1-like two-stream instability.

Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing; does not touch rule 6 as adopted. Says
nothing about the data favouring the framework or LCDM.

## 0. What the record already holds (read before freezing)

- AEK1 (closure_2026_11_28/AEK1_aether_kinetic_law_frame): C_u+ = law frame with aether kinetic terms; c14 = 0 forced,
  c13 = 0 (GW170817), c2 = c123 = (s/c)^2 with the window s_gal <= s <= s_web; its Q4 keyed mu_K on |a[u]| and is
  EMPTY (negative inertia, flat-key W bound, UV band). Q4(iii): with mu_in at the KiDS ceiling and the frame standing
  first, the cold part inside R_k is 0.0004-0.044 of demand against 0.345 / 0.215 (`aek1_numbers.json` Q4
  M1_ratio_at_mu_in). Q4(ii): the frame can stand only if rho_d / rho_law < 0.6-8 %.
- SKV1 (closure_2026_11_22/SKV1_velocity_coupling_engine): a held-dust coupling chi(u) keyed on dust speed over the
  galaxy's circular speed (a galaxy-frame quantity, not covariant): NO TERM PASSES, relative mode 13-74 e-folds per
  transit. Its no-ghost line had the form 1 + mu - Psi (...)[chi' + 2 u chi''] > 0.
- No lane on the record keys anything on gamma_rel = -u.n or on omega^2 (grep of closure_2026_11_2*, neon_push).
- W1 (SLR1 REQUIREMENTS.md:17): mu_K >= 8.89e6 per Mpc at BBN and >= 198 per Mpc by z 3400; galaxy side, static wells:
  KiDS host-free <= 1.00 / 0.77 per Mpc, SPARC <= 7.08 / 5.62.

## 1. The construct C_slip

AEK1's C_u+ with c13 = c14 = 0 and c123 = (s_gal/c)^2 of each cell, and the dust term of Eq. A with
mu_K^2 -> f(gamma_rel), gamma_rel = -g_mn u^m n^n >= 1:

  L_dust = f(gamma_rel) (Q - 1)^2 / (2K),   Q = sqrt(-g^mn d_m tau d_n tau),   n_m = -d_m tau / Q.

f(1) = mu_hi^2 with mu_hi = 8.89e6 per Mpc (the BBN line; gamma_rel = 1 on FRW, so f(1) is the value BBN and the CMB
see). x = gamma_rel - 1.

Variant C_vort: mu_K^2 -> f(omega^2), omega^2 = omega_mn omega^mn of u (or of n).

## 2. Tests

**T1, rest lemma (exact, sympy).** Show: (a) gamma_rel = 1 iff u = n (timelike unit vectors, reverse Cauchy-Schwarz);
(b) on FRW u = n by isotropy, so x = 0 and dx is second order in the relative velocity (no linear key term);
(c) in a static spacetime where u and n are both proportional to the static Killing vector (a standing law frame and a
standing clock), gamma_rel = 1. Consequence graded: cold dust that comes to rest in a well where the frame stands has
mu_K = mu_hi, and the ratio mu_hi / (galaxy-side W1 line) is printed for KiDS (1.00 / 0.77) and SPARC (7.08 / 5.62).
Word: STANDING DUST FAILS W1 if the ratio > 1 on a footing (it is a number fixed by section 1, so this is an exact
statement), else STANDING DUST MEETS W1.

**T2, transit Hessian (the graded dynamical test).** Flat space, c = 1 internally, one dimension along the flow, short
wavelength (gravity and expansion dropped; disclosed). Fields tau and the law frame's velocity w (u = Gamma_w (1, w)):

  L = f(gamma) (Q - 1)^2 / (2K) + (1/(4K)) [ C (d_t w)^2 - c123 (d_x w)^2 ],
  Q = sqrt(tau_t^2 - tau_x^2),  gamma = Gamma_w (tau_t + w tau_x) / Q.

C = C_law = 2 a0^2 / (a0 + a)^2 (AEK1 A2, longitudinal) at a = v_f^2 / R_k (deep-law acceleration at R_k).
Background: frame standing, w = 0; dust streaming inward at v0, tau = Q0 gamma0 (t - v0 x), gamma0 = (1 - v0^2)^(-1/2).
The w tadpole (the key's drag on the frame) is assumed balanced by the held law's background force; its size is
printed as a ratio to the frame's own law force density rho_law a, reported, not graded.
Q0 from the transit dust's charge at fixed N: Q0 - 1 = K rho_d c^2 / f(gamma0) (leading order), rho_d =
rho_bg_over_rho_law (AEK1 Q4, per cell) x rho_law(R_k), rho_law = v_f^2 / (4 pi G R_k^2).
Expand L to second order in (delta tau, w), plane waves exp(i(k x - omega t)), det M(omega, k) = 0 (a quartic in
omega). Derive symbolically with generic f0 = f(gamma0), f1 = f'(gamma0), f2 = f''(gamma0); evaluate with mpmath at 50
digits.

Lines, per cell and key:
- E (endpoints): f(1) = mu_hi^2, and f(gamma) <= mu_lo^2 for every gamma >= gamma(v_k), mu_lo = 1.00 / 0.77 per Mpc
  (KiDS ceiling of the footing). Keys are built to meet E by construction at the footing's smallest v_k.
- G0 (ghost): the kinetic Hessian d^2 L / d(qdot) d(qdot) of (delta tau, w) positive definite in the frame's rest frame
  OR in the dust's rest frame (boost the background). Both signs printed.
- N (two-stream / gradient): N = max over real k in [2 pi / R_k, 2 pi / (1 pc)] (400 log points) of Im omega(k) x
  R_k / v0. PASS if N <= 1 (at most one e-fold per crossing of R_k).
- A key PASSES T2 on a footing if E, G0 and N pass in all 12 cells of that footing.

Keys (frozen, 12), x_e = (smallest v_k of the footing)^2 / (2 c^2):
- K1(n): f = mu_lo^2 + (mu_hi^2 - mu_lo^2) / (1 + (x/x_c)^n), n in {1/2, 1, 2, 4, 8}, x_c set so f(x_e) = 2 mu_lo^2.
- K2(n): f = mu_lo^2 + (mu_hi^2 - mu_lo^2) exp(-(x/x_c)^n), n in {1/2, 1, 2}, x_c set so f(x_e) = 2 mu_lo^2.
- K3(w): ln f = ln mu_hi^2 + (ln mu_lo^2 - ln mu_hi^2) (1 + tanh((log10 x - log10 x_m)/w))/2, w in {0.25, 0.5, 1, 2}
  decades, x_m set so f(x_e) = 2 mu_lo^2.
(Since 2 mu_lo^2 > mu_lo^2 the E line uses f <= 2 mu_lo^2, i.e. mu <= sqrt(2) mu_lo; disclosed: a factor 1.41 on the
ceiling, generous.)
Also derived and printed: the analytic condition(s) on (f0, f1, f2) for G0 and for real omega, as the sympy gives them.

Reported, not graded: two band rows (v0 = 100 and 300 km/s, other inputs of the log M_b 10.45, z 0, k 3 cell); the drag
ratio; the dust's own sound speed c_s^2 = (Q0 - 1)/Q0 (OUT1 L3) against v0.

**T3, amount (conditional, read back).** AEK1 Q4 M1_ratio_at_mu_in per cell against 0.345 / 0.215: reported as the
amount IF the dust is at mu_lo while inside R_k. Not recomputed.

**T4, vorticity key (exact).** Show: omega_mn[n] = 0 identically (n is hypersurface-orthogonal); omega_mn[u] = 0 on
FRW and for any spherically symmetric u. Word: VORTICITY KEY INERT IN SPHERICAL INFALL if both hold (the key then gives
f(0) = mu_hi^2 in every cell of the record, all spherical).

## 3. Known answers (must pass before any graded word is read)

- KA1: f1 = f2 = 0: the dust branch is boosted dust sound, omega = k (v0 +- c_s)/(1 +- v0 c_s) (residual 0, sympy),
  and the frame branch omega^2 = (c123/C) k^2, decoupled.
- KA2: v0 -> 0: the dust sound speed is c_s^2 = (Q0 - 1)/Q0 (OUT1 L3, residual 0).
- KA3: C_law(a = 0) = 2 (AEK1 A2); AEK1 M1_ratio values read back equal the json to 1e-12.
- KA4: v_k, R_k, v_f per cell read from neon01.json equal NEON01's printed ranges (163-579 / 171-606 km/s).
- KA5: SI hand check of one cell's Q0 - 1 and x_k = v_k^2/(2c^2).

## 4. Wrong twins (each must change a printed word or fail a KA)

- MT1: gamma computed with w = 0 (the frame coupling dropped): T2's frame-dust mixing vanishes; the grader must then
  return a different T2 word in at least one key, or the twin is reported as NOT BITING.
- MT2: the frame's kinetic sign flipped (C -> -C): G0 must read FAIL in every cell, or the twin is NOT BITING.

## 5. Lane word (per footing)

- NO VERDICT if any KA fails or any quartic root has residual > 1e-8 relative.
- SLIP KEY CLOSED if T1 reads STANDING DUST FAILS W1 and no key passes T2.
- CLOSED AT REST, TRANSIT WINDOW (CANDIDATE) if T1 FAILS and at least one key passes T2.
- SLIP KEY OPEN (CANDIDATE) if T1 MEETS W1 and a key passes T2.
T4's word is printed beside it. CANDIDATE is never a result.

## 6. Priors (before any number)

T1 STANDING DUST FAILS W1: 0.98. T2 no key passes: 0.70. T4 INERT: 0.95. Lane SLIP KEY CLOSED: 0.70.

## 7. Limits written now

One-dimensional, longitudinal, flat-space, short-wavelength Hessian; transverse modes, gravity (Jeans), expansion and
the GR constraint mixing (AEK1's K_0 factor) are not in T2. The background drag on the frame is assumed balanced. Keys
are the 12 frozen families, not every function; the analytic condition is printed so the class can be judged. The
single-valued clock folds (record); T2 is a statement about the smooth pre-fold transit only.
