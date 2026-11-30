# NEON05 criteria: is the khronometric lambda term an energy outlet for the joint? (frozen 2026-11-29, before any script or number)

**This lane adds a new constant, lambda_kh (sign free).** It is not in Eq. A, not derived, and not fixed by any record
number. Written by Claude (Opus 5.5) as a follow-up to an idea from Gemini's model "Neon" (NEON03 found the term's
flux; Neon's path). It is not Neon's own work. Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, side by side, never pooled. kappa = 1/2 and 5.41 FITTED.
Adopts nothing. Says nothing about the data favouring the framework or LCDM. Not blind.

## 0. What I had seen when writing this

Read: `neon_push/01_THEORY.md`, `work/README.md`, NEON03 RESULT.md (the identity S_k = D^b dL/dK_bk; C1 = K^2 has
EXIT NONZERO, not sized), OUT1 RESULT.md, `out1_numbers.py` and `out1_numbers.json` (12 rows: R_k, v_k, V, F_T,
P_out, rho_d at R_k, H6 / H7 sound-speed lines carried to R_k), SV2 README and `iter_2_repair/sv2_iter2.py` (the
frozen-metric leaf Lagrangian L2 and its closed form (Pi + l2 k^2)/(1/Z + alpha/2K), l2 = (beta + lambda) c^2 / 2K),
SLR1 REQUIREMENTS.md (W1, H1-H14, the closed-key list), MDF1 RESULT.md lines 1-60, NOGO1 THEOREM.md lines 1-40,
ACT2 RESULT.md line 59 (skin = 1/mu_out = 0.11 pc), MSE1 `mse1_numbers.json` (x_k, x_ta), NEON01 / NEON02 formats.

Before writing this I sketched the falling-background quadratic action by hand (no script, no number). The sketch
gives, in the Jeans-swindle sub-horizon limit, omega^2 = -[mu^2/(mu^2 + k^2)] (4 pi G rho + lambda c^2 k^2 / 2) /
(1 + 3 lambda / 2), a kinetic coefficient proportional to (1 + 3 lambda/2) / (4 pi G rho / c^2 + lambda k^2 / 2), and
a held-background analogue with f replaced by f - 1. That is the mimetic-matter structure (one sign a ghost, the
other a gradient instability). A hand order of magnitude of the bound flux at R_k gave about 1e49 |lambda| W. These
sketches are what the scripts must confirm or overturn; nothing below is graded on them.

## 1. The term

    L_lambda / sqrt(-g) = -(lambda_kh / 4K) K^2,   K = nabla_m n^m (the expansion of the clock's normal), K = 4 pi G

SI: the energy-density prefactor is c^4 / (16 pi G) per unit of K^2 (K in 1/m). Identity (NEON03 section 2): the
clock-frame energy flux of the term is S_k = D^b Pi_bk with Pi^ab = dL/dK_ab = -(lambda / 2K) K h^ab, so
S_k = -(lambda / 2K) D_k K, in SI S_r = -(lambda c^5 / 8 pi G) d_r K (W/m^2). lambda_kh = 0 is Eq. A.

Not a reused closed key: SLR1 section 4 closes the clock's expansion theta as a SWITCH KEY for the dust stiffness
(TK1). This lane keeps mu_K constant per line and adds theta only as a quadratic kinetic term, so TK1's hypothesis (a
stiffness mu_K(theta)) is dropped. SV2 iter_2 tested lambda for another purpose (removing the instantaneous mode),
with the metric frozen.

## 2. Inputs (read only)

- Cells: OUT1's 12 rows (z 0; k 2 / 3; log M_b 9.4 / 10.45 / 11.5; two footings), rebuilt with OUT1's model from
  `closure_2026_11_24/MSE1_multistream_held_edge/mse1_numbers.json` (x_k, x_ta): Plummer baryons b = 0.3 r_M, the law,
  v_k = sqrt(2 int_{R_k}^{R_ta} g dr), V = (8/9) R_k / t0, P_out = F_T v_k / 2, rho_d = 2 k Qdot / (4 pi R_k^2 v_k),
  cosmology H0 = 67.4 km/s/Mpc, Omega_m = 0.31, Omega_L = 0.69 (as OUT1). L_* = 21.7 / 22.9 pc (QX17B, via OUT1).
- Skin thickness delta = 0.11 pc (ACT2: 1/mu_out; OUT1, MDF1, NEON03 A3).
- Stiffness lines (per Mpc), W1 of SLR1: galaxy side KiDS 1.00 (canonical) / 0.77 (alt); z 3400 line 198; seed lines
  1e5 and 1.8e6; BBN line 8.89e6. Reported beside them, not gating: SPARC 7.08 / 5.62.
- Rows: SLR1 H2, H3, H5, H6, H7, H10, H12, H14 (lines quoted in section 6).
- Constants SI: G = 6.6743e-11, c = 2.99792458e8, pc = 3.0856775814913673e16 m, Msun = 1.98892e30 kg (as OUT1).

## 3. Check 1: the mode

Quadratic Lagrangian, built by sympy from covariant pieces, weak field, Minkowski background with the Jeans swindle,
plane waves exp(i(k x - omega t)). Fields: metric potentials Phi (lapse), Psi (spatial), shift B (g_0i = d_i B), and
the clock displacement sigma (tau = t + sigma); the polarization P on the held background.

Pieces (each derived by sympy from the definitions in 01_THEORY.md section 1.3, not typed in):
- GR: sqrt(-g) R / (4K) to second order in (Phi, B, Psi).
- Q, ln Q, A_m = -h_m^n d_n ln Q, n^m and K = nabla_m n^m to the order needed. Expected first-order objects:
  D = delta Q, delta A_i = -d_i D, delta K, the gradient part of delta^2 Q. Whatever sympy returns is used.
- Dust: sqrt(-g) mu^2 (Q-1)^2 / (2K) about Q0 = 1 + q0: keep p'' (delta Q)^2 / 2 and p' times the gradient part of
  delta^2 Q, with p' = rho0 (the background charge density in K units). Truncation rule (frozen): drop every O(rho0)
  term without two spatial derivatives (sub-horizon order Kc rho0 / k^2 << 1), and p0 = O(q0^2).
- Legendre sector: P.A - W(K|P|) at second order: -P.grad D - (K/2) P.Mt.P - (gamma F''/2)(div P)^2, with Mt from
  W*'' of Eq. A's Legendre form (sympy, KA7); charge term -(C/2)(grad (sigma + B))^2 with C = Pi (held) or rho0
  (falling); background P0 terms of order a0/omega dropped as in SV2.
- The lambda term: -(lambda / 4K)(delta K)^2.

Backgrounds:
- **Falling** (A = 0, P = 0): x = 0 (Mt = 1), F''(0) = 0 (the adopted blend is q^6 near 0), C = rho0, dust term at
  each stiffness line. rho0 = rho_d at R_k (the cell) and rho_c0 = (5.41/6.41) rho_m0 (FRW today).
- **Held** (static clock, slaved P): x = g(R_k)/a0, f = 1/(khat.Mt^-1.khat) in [1+x, (1+x)^2], gamma = K L*^2 / 2,
  F'' = 1 (q >= 1 at R_k, OUT1), C = Pi(R_k). mu = 0 and the galaxy lines.

Derive: the dispersion omega^2(k, lambda) from the determinant of the linear equations (B kept in the action, gauge
fixed in the equations), and the reduced one-field action L = T omega^2 |Y|^2 + U |Y|^2 in two gauges (Newtonian
B = 0; unitary sigma = 0). The mode's energy sign is sign(T) (averaged-Lagrangian energy omega dL/domega).

Report the regimes k >> mu and k << mu, the group speed in each, and per sign of lambda on each background:
- **HEALTHY**: T > 0 and omega^2 > 0 on the band (or omega^2 < 0 only at the lambda = 0 Jeans level, see H12);
- **GHOST**: T < 0 somewhere on the band;
- **UNSTABLE**: T > 0 and a lambda-driven growth faster than the homogeneous Jeans rate (H12 below).

## 4. Check 2: escape kinematics

Band B = [2 pi / R_k, 2 pi / delta] (wavelengths from the skin to R_k), log grid of 4001 points. WKB: only k with
omega(k) >= 10 omega_bg count, omega_bg = max(v_k / R_k, sqrt(4 pi G rho_d)). Falling background at rho_d of the cell.

E(lambda, cell, line) holds iff some k in B has omega^2 > 0, the WKB condition, and outward group speed
c_g = d omega / dk > v_k. lambda_esc = the smallest |lambda| of a sign at which E holds (scan |lambda| from 1e-24 to
the edge of the domain, lambda > -2/3 so that 1 + 3 lambda/2 > 0, and to 1e3 for lambda > 0; refine by bisection
to 1e-4 relative; check that E holds for every larger |lambda| on the scan). Per cell, per line, both footings.
Words per sign: **ESCAPE MET** at |lambda| >= lambda_esc in every cell of the footing / **NO ESCAPING MODE**.
Reported, not graded: the held-background lambda at which the held mode's c_g exceeds v_k (those waves are inside).

## 5. Check 3: size

- **S-sign (graded):** the energy carried by the escaping falling-region waves has the sign of T at the escaping k.
  If T < 0 at every escaping k, the waves remove negative energy: R_E <= 0 < 1, **SIZE FAILS (NEGATIVE ENERGY)**, at
  any amplitude and any front model.
- **S-wave-max (graded only if T > 0):** generous upper bound P_w = 4 pi R_k^2 eps_skin (c_g* - v_k),
  eps_skin = |lambda| c^4 K_s^2 / (16 pi G), K_s = v_k / (c delta) (the clock stopping from v_k over delta), c_g* = the
  largest escaping group speed. P_w < P_out in some cell: **SIZE SHORT**. P_w >= P_out in every cell: **SIZE NOT
  GRADED (UPPER BOUND ONLY)**, because a solved front is needed (that would need the moving skin solved with the
  term in place and the Cherenkov resonance omega = (v_k + V) k computed).
- **S-bound (diagnostic, the brief's bound flux):** F_b = 4 pi R_k^2 |lambda| c^5 |d_r K| / (8 pi G) at R_k^+ for the
  infalling stream (K = -(1/c)(2 v / r - g / v), v' = -g / v), its direction sign(-lambda d_r K), and
  lambda_b = P_out / (F_b / |lambda|). Graded as an UPPER BOUND reading only: this flux rides on the infall's own
  K(r) at every radius, with or without a front. It does not enter the word.

## 6. Check 4: cost elsewhere (rows), per sign, per line, both footings

- (a) FRW: derive by sympy (minisuperspace N, a, tau) the Friedmann equation with the dust clock and lambda; G_cosmo / G
  and G_N / G (static, check (c)). H3: |G_cosmo / G_N - 1| read as |Delta H^2 / H^2| <= 0.067 (the record's stiff-phase
  line, my translation). H2 (dust-like early) and H14 (no exchange with dark energy): PASS if the dust charge stays
  conserved and no exchange term appears.
- (b) growth: the lambda part of omega^2 on the falling FRW background, delta omega^2 = -[mu^2/(mu^2+k^2)] lambda c^2
  k^2 / (2 b) with b = 1 + 3 lambda/2 (or whatever check 1 returns), physical k, rho_m(z) = rho_m0 (1+z)^3:
  - H5: |delta omega^2| / (4 pi G rho_m(z)) <= 0.07 at k = 0.1 h/Mpc comoving, z in {0, 0.5, 1, 2, 3} (my reading of
    "web gain 1 within ~7 %");
  - H6: c_eff = sqrt(|delta omega^2|) / k <= 330 km/s at k = 1 h/Mpc, z = 0 (the generous end of 270-330);
  - H7: c_eff <= 13 km/s at k = 2 pi / (0.42 Mpc/h) comoving, z = 2.5 (the generous end of 6-13).
  For lambda > 0 the same magnitudes are applied to the anti-pressure.
- H12 (health), on the falling FRW background today (rho_c0) and in the cell's falling region (rho_d), k up to
  2 pi / delta: FAILS if GHOST anywhere there; FAILS if UNSTABLE, defined as
  [mu^2/(mu^2 + k^2)] |lambda| c^2 k^2 / (2 b) > 4 pi G rho at some such k with lambda > 0.
- (c) static law: PASS if K = 0 identically for a standing clock in a general static metric (sympy) and G_N is
  unchanged. Held-region perturbations are reported under check 1.
- (d) tensors: PASS if c_T^2 = 1 exactly with lambda (sympy, transverse-traceless mode on FRW). H10 static part: PASS
  if (c) passes. Preferred-frame PPN for a moving Solar System: NOT COMPUTED (stated; it can only block an OPEN word).
- Published bounds, quoted from memory, **PROVISIONAL**, never gating: BBN on G_cosmo / G_N (Carroll and Lim 2004),
  CMB / LSS on G_cosmo / G_N (Audren et al. 2013, 2015), PPN alpha_1, alpha_2 of khronometric theory (Blas, Pujolas and
  Sibiryakov 2011), mimetic sound speed (Chamseddine, Mukhanov and Vikman 2014) and its ghost (Ramazanov et al. 2016;
  Ijjas, Ripley and Steinhardt 2016; Firouzjahi, Gorji and Mansoori 2017).

## 7. Verdict

Order of lines: E, S, H12, H3, H5, H6, H7, (c), (d). For each sign of lambda and each stiffness line, the window
closes at the first line j such that no |lambda| passes lines 1 to j in every cell of the footing.

- **OUTLET WINDOW OPEN** on a footing if some (sign, |lambda|, line) passes E, S and every row, with every row
  computed.
- **OUTLET CLOSED** on a footing if every (sign, line) closes; name the closing line per sign and line.
- **NO VERDICT** if some (sign, |lambda|, line) passes every computed line but S is NOT GRADED or a row is NOT
  COMPUTED, or if a known answer fails.

## 8. Known answers (a failure gives NO VERDICT)

- KA1: held background, metric frozen (Phi = Psi = B = 0), mu = 0: the derived omega^2 equals SV2's closed form
  (Pi + l2 k^2) Z, Z = K f + gamma k^2, l2 = lambda c^2 / 2K, alpha = 0 (sympy residual 0); at lambda = 0 it is OUT1 L4.
- KA2: falling, lambda = 0, to first order in k^2 / mu^2: omega^2 = -4 pi G rho0 + (Q-1) c^2 k^2 with
  Q - 1 = K rho0 / mu^2 (OUT1 L3's c_s^2 at Q -> 1, and the Jeans rate).
- KA3: mu -> oo: c_s^2 = -lambda / (2 + 3 lambda) and Jeans factor 1 / (1 + 3 lambda/2) (mimetic gamma = -lambda,
  PROVISIONAL literature); mu = 0, rho0 = 0 with the Legendre's 2 replaced by a free alpha: c_s^2 = lambda (2 - alpha) /
  (alpha (2 + 3 lambda)) (khronometric, beta = 0, PROVISIONAL literature).
- KA4: the two gauges give the same omega^2 (residual 0) and the same sign of T.
- KA5: FRW: G_cosmo = G / (1 + 3 lambda/2) (khronometric, beta = 0, PROVISIONAL literature) and a^3 mu^2 (Q-1)/K conserved.
- KA6: the cell model reproduces OUT1's R_k, v_k, V, P_out and rho_d / rho_m0 to <= 1e-9 relative; at lambda = 0 the
  flux S_k is identically 0.
- KA7: the Hessian of W*(A) = (a0^2/K)(u - ln(1+u)), u = |A|/a0, has eigenvalues 1/(K(1+u)^2) along A and
  1/(K(1+u)) across, which is SV2's Mt^-1 / K.

## 9. Wrong twins (each must bite)

- MT1: the sign of lambda flipped inside the Lagrangian (the code builds +(lambda/4K) K^2 while the grader reads lambda
  as the coefficient of -(lambda/4K) K^2). Must flip: the held-background health word for lambda > 0 (HEALTHY to GHOST
  or UNSTABLE), and the per-sign closing lines swap.
- MT2: the metric frozen in the falling-background dispersion (gravity mixing off, as in SV2's leaf model). Must flip:
  the lambda > 0 closing line moves off E (the falling mode becomes real with positive energy).

## 10. Priors (before any number)

Lane word OUTLET CLOSED on both footings 85 %. Falling background: lambda < 0 a GHOST 80 %, lambda > 0 has no real mode
80 %. Held background lambda > 0 HEALTHY 85 %. G_cosmo = G / (1 + 3 lambda/2) 90 %. c_T = c exactly 95 %. Static law
untouched 99 %. lambda_esc at the cosmological lines near 2 (v_k / c)^2, 6e-7 to 8e-6, 70 %. H7 cap near 4e-9, 70 %.
KA4 passes 80 %.

## 11. Not in scope

A solved moving front with the term (only its sign and an upper bound are graded); FRW perturbations beyond the
Jeans-swindle sub-horizon limit; the strong-field and 1PN pieces; beta and alpha terms; the momentum line (edge
tension, MDF1 wall 2); delivery. A Lean certificate is not written for this lane.
