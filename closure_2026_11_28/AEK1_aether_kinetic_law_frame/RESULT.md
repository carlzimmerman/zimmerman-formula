# AEK1 RESULT: C_u+, Einstein-aether kinetic terms on the law frame (2026-11-29 UTC)

Scratch theory lane, untracked. Nothing added, committed or pushed; nothing downloaded; no existing file edited. Criteria
`FROZEN_CRITERIA.md`, sha256 469b98bdc126995175799cc8df192e4ee345bd9f2aa25f0b4c635cc09382e4d5, frozen 2026-11-29T04:16:31Z
after `INVENTORY.md` and before any script (`FROZEN_SHA256.txt`). Not blind (INVENTORY.md section 4). Amendments A0
(implementation), A1-A3 (POST HOC) in `AMENDMENTS.md`. Cold dark energy is a gravitating field component, never a
particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not theory closed.
CANDIDATE is never a result. Nothing here says the data favour the framework.

## 1. Words

| | frozen word (canonical / alt) | what decides it |
|---|---|---|
| **Lane** | **EMPTY / EMPTY** | Q4 is EMPTY (frozen rule: EMPTY if Q1 or Q4 is EMPTY) |
| Q1 the frame's joint | **EMPTY / EMPTY** as frozen; **NOT EVALUABLE** on the POST HOC reading (A1, A2) | frozen run: u's centre folds before the front reaches any R_k (12 / 12 cells); held-core run (A1): window open in 6 / 5 cells at the primary web line, 0 / 0 at the strict one; Cherenkov not decidable (A2) |
| Q2 law switch-on from FRW | **WINDOW (CANDIDATE) / WINDOW (CANDIDATE)** | the c123 term sources P from P = 0 (A1); the run reaches 0.9 p_law before its fold |
| Q3 energy of standing | **NOT EVALUABLE** (frozen run folds); **EMPTY** on the held-core run (A1): f_out by the age 0.64-0.83 / 0.61-0.82 < 0.9 | |
| Q4 frame-acceleration key | **EMPTY / EMPTY** | (i): a smooth key gives u negative inertia from z 3400 down to z 11.6-71; flat shapes and the UV band fail too |
| known answers KA1-KA6 | all PASS | |
| MUTATE MT1 / MT2 / MT3 | BITE / BITE / BITE | |

Priors (frozen) against outcome: Q1 EMPTY 0.75 (came out EMPTY as frozen); Q2 WINDOW 0.70 (WINDOW); Q3 EMPTY 0.45 (NOT
EVALUABLE frozen, EMPTY post hoc); Q4 EMPTY 0.80 (EMPTY); lane EMPTY 0.80 (EMPTY).

Said plainly:
- **The kinetic terms do switch the law on.** L4's wall is lifted. With c123 = c1 + c2 + c3 != 0, u's equation is
  dP/dt = (c123 c^2 / 8 pi G) grad(div v). It is not homogeneous in P. From an FRW start, d^2 p/dt^2 =
  -(s^2/2) grad(4 pi G rho), with s^2 = c123 c^2. Any density gradient switches the law on.
- **But only c14 = 0 exactly is healthy, and then the frame folds.** The law's own Legendre term acts on u as an aether
  c14 term worth exactly 2 at a = 0. That is the pole of the spin-0 kinetic coefficient 2C/(2 - C).
  - c14 > 0 is ill-posed around FRW.
  - c14 < 0 is ill-posed in galaxies at high k (gamma_L screens the law's part there).
  - So c14 = 0 is forced, a tuning (c4 = -c1).
  - With c14 = 0 the reduced spherical system is a degenerate nonlinear wave. Starting from a geodesic frame, it forms a
    gradient catastrophe at the centre at t = 8.6 r_M / s. That is 0.06-0.46 Gyr at the galaxy line's s, before the
    standing front reaches R_k in every cell. The frame folds as the clock did.
- **The mode-speed window, read past the fold by holding the core at the law (POST HOC).** The window is
  s_gal <= s <= s_web.
  - Galaxy side: s_gal ~ (2/3) sqrt(x_k) v_f (T1 within 5-8 % of (2/3) x^1.5) = 184-519 km/s (canonical) / 202-572 (alt).
  - Web side: s_web = 309 km/s on both footings at the primary line (k = 0.1 h/Mpc, z 0.25), 103 at k = 0.3, 1029 at
    k = 0.03.
  - It is open only for the low-mass cells: 6 / 12 canonical, 5 / 12 alt. That means c123 ~ 4e-7 to 1e-6.
  - No single s serves every cell: log M_b 11.5 needs 400-572 km/s.
  - At the strict k the window is empty.
- **Cherenkov does not decide it.** At long wavelengths the spin-0 mode is subluminal at the solar circle for every
  BBN-allowed c2 (0.62 / 0.54 c at most). In the ultraviolet, where gravi-Cherenkov limits come from, gamma_L makes it
  superluminal wherever q >= 1. In the IGM it is subluminal at every k (<= 5.8e-3 / 5.3e-3 c), but heavy there, and its
  coupling to matter was not computed.
- **The frame-acceleration key fails like AKD1, and in two more ways.**
  - It is a different field's acceleration, but the law's healthy |a|^2 term now sits on u. The key's negative copy
    therefore competes with it through the same number R = p (mu0 q0 / g_c)^2: 3.9e14 / 4.2e14 at z 3400 for AKD1's g_c,
    still 1.3e10 / 1.1e10 at g_c = g_min.
  - Shapes flat at a = 0 escape that. They hit a shape-free bound instead: W >= (4 pi G rho_d / (mu_lo g_min))^2 =
    3.8e-3 / 5.3e-3 (1+z)^6 at the cosmic mean, which is above 1 from z 1.53 / 1.39.
  - Where q >= 1, any key slope at all gives an ultraviolet ghost band (A3).

## 2. The construct and the equations (`aek1_derive.py`, sympy, every residual 0)

C_u+ = FLH1's C_u + -(1/(4K))[c1 (nabla u)^2 + c2 (div u)^2 + c3 nabla_a u_b nabla^b u^a - c4 a^2]. In the Newtonian
reduction (u = (1, v/c), a = dv/dt + grad Phi, P auxiliary):
- **A1, u's equation.** -d_t[P + c14 a/(8 pi G)] + d_x[c123 c^2 v_x/(8 pi G)] = 0. With c_i = 0 and P = 0 it vanishes
  identically, which is FLH1 L4 (KA1). With c123 != 0 and P = 0 the residual is c123 c^2 v_xx/(8 pi G): the law is
  sourced. For a curl-free tilt the c1, c2 and c3 gradient terms all reduce to c123 (div v)^2, up to a divergence.
  The law: 4 pi G J'(a) = a0 a/(a0 + a), so g = g_N + 4 pi G P is the simple-mu law. The static law is unchanged.
- **A2, spin-0 sector with the GR constraint.** Write C for u's total |a|^2 coefficient. Then:
  - K_0 = 2C/(2 - C) and c_S^2 = c123 c^2 (1 - C/2)/C.
  - The law contributes c14_law = 2 a0^2/(a0 + a)^2 (longitudinal) and 2 a0/(a0 + a) (transverse). That is exactly 2 at
    a = 0, the pole of K_0: strong coupling on FRW.
  - With gamma_L on (q >= 1): C_law(k) = C_law / (1 + (Lstar k)^2 (a0/(a0+a))^2 / 2).
  - With the key: C(0) = 2(1 - R), so K_0 = 2(1 - R)/R.
- **A3, energy.** e = (sigma^2/4) theta^2 + G_F(p) - y p, with d_t e + d_x[-(sigma^2/2) theta (F - y)] = 0 and
  U'' = F' > 0. The static law is the energy minimum. The geodesic start holds the excess
  E0 = M_b v_f^2 int x^2 [y p_law - G_F(p_law)] dx.
- **A4, FRW.** dP/dt + 2 H P = -(c123 c^2 / 8 pi G)(k/a)^2 v (Hubble term m = 2 from the a^3 measure). For a frame
  geodesic with the dust, p / g_N = (s k / H0)^2 I_m(a) / (3 Omega_m).
- MT3 (GR coefficient 1/(4 pi G)) breaks the C = 2 degeneracy identity and four other checks: it bites.

## 3. Numbers, both footings (`aek1_numbers.out`, `aek1_front.out`)

| quantity | canonical | alt | line |
|---|---|---|---|
| H-line: c14 = +2.5e-5 (PPN edge) | ill-posed around FRW (growth 2.5e-3 k s) | same | well posed |
| H-line: c14 = -2.5e-5 | ill-posed in galaxies and the Solar System at k Lstar >~ 2/sqrt(|c14|) = 400 (growth -> 200 k s) | same | |
| H-line: c14 = 0 | well posed except degenerate at a = 0 | same | |
| frozen front (b = 1 r_M): centre folds at sigma tau | 9.14 / 8.62 (N / 2N; 8.67 at dx 0.0125) | same (dimensionless) | |
| front reached at the fold | x ~ 4-5 (T1(4) = 5.1) | same | R_k at x_k 6.3-24.1 |
| fold time / standing time at R_k | 0.13-0.90 (12 / 12 fold first) | 0.12-0.76 (12 / 12) | >= 1 |
| fold time at s = s_gal | 0.073-0.458 Gyr | 0.061-0.373 Gyr | |
| A1 held-core run: T1(x_k) (sigma tau to 0.9 p_law) | 9.6-65.1 (analytic (2/3) x^1.5: 10.4-68.3) | 11.3-74.4 | |
| A1: s_gal (stand at R_k within t_dyn) | 184-519 km/s | 202-572 km/s | |
| A1: s by the age (generous) | 6.1-30.5 km/s | 6.4-32.2 km/s | |
| web line p/g_N | 0.03677 | 0.03677 | (direct lensing reading 0.0355) |
| s_web, z 0.25, m = 2: k 0.03 / 0.1 / 0.3 h/Mpc | 1029 / 309 / 103 km/s | same | |
| s_web at k 0.1: m 1 / 3; z 0 | 209 / 390; 284 km/s | same | |
| window cells (of 12): primary / strict / lenient / m1 / m3 | 6 / 0 / 12 / 3 / 8 | 5 / 0 / 12 / 1 / 8 | >= 1 at primary |
| one s for all 12 cells | needs >= 519 > 309: none | needs >= 572 > 309: none | |
| c123 = (s/c)^2 inside the window | 3.8e-7 to 1.06e-6 | 4.5e-7 to 1.06e-6 | BBN c2 <= 0.0952 |
| solar circle a / a0 | 2.214 | 1.832 | |
| long-wavelength c_S / c at c2 = 0.0952 | 0.623 | 0.541 | B4 frozen: >= 1 |
| c123 needed for c_S >= c there | 0.316 (3.3 x BBN) | 0.497 (5.2 x BBN) | |
| at the window's s: c_S / c at the solar circle / in the web | 1.3e-3 / 2.1e-5 | 1.3e-3 / 1.9e-5 | |
| IGM (p = 4.1e-4 / 3.4e-4 a0 at the R10 line): max c_S / c | 5.8e-3 | 5.3e-3 | |
| Q3 E0 inside R_k | 1.74-2.55 M_b v_f^2 (6.3e49-8.0e52 J) | 1.80-2.61 M_b v_f^2 (7.1e49-9.1e52 J) | |
| Q3 f_out at t_dyn / by the age (A1 run) | -0.01-0.09 / 0.64-0.83 | 0.00-0.24 / 0.61-0.82 | 0.9 |
| Q4(i) smooth key R(3400) at g_c AKD1 / 1e-3 a0 / g_min | 3.9e14 / 1.4e12 / 1.3e10 | 4.2e14 / 9.3e11 / 1.1e10 | 1 |
| Q4(i) ghost lasts to z | 11.6 / 31.3 / 69.1 | 11.4 / 33.4 / 71.4 | |
| Q4(i) flat key: W bound at z 0; W = 1 at z | 3.78e-3; 1.53 (W(3) = 15.5) | 5.35e-3; 1.39 (W(3) = 21.9) | 1 |
| Q4(i) UV band (A3): unstable for lambda < | 5.9 pc (z 0), 55 pc (z 1), all scales (z 3) | 7.5 / 74 pc, all | |
| Q4(ii) frame can stand at R_k only if rho_d / rho_law < | 0.008-0.077 | 0.006-0.056 | |
| Q4(ii) background rho_d / rho_law at R_k | 3.6e-4 to 1.9e-3 | 3.3e-4 to 1.7e-3 | |
| Q4(iii) cold mass inside R_k at mu_in = KiDS ceiling (frame first) | 0.0007-0.044 of demand | 0.0004-0.026 | 0.345 / 0.215 |

## 4. Answers to the brief, question by question

**Q1 (a) stands? (b) geodesic on the web?**
- In the frozen run the frame does not stand: its centre folds first in every cell. Past the fold the equations give no
  answer.
- With the core held at the law (A1), the front follows T1 ~ 0.95 (2/3) x^{3/2} r_M / s. It stands at R_k within t_dyn
  if s >= s_gal, and stands within the age for s >= 6-32 km/s.
- On the web, p / g_N = (s k/H0)^2 I / (3 Omega_m) with I = 0.365 (m = 2, z 0.25). Fast modes therefore put the law on
  the web as the brief said: for s = 0.3 c (c2 at BBN), p / g_N ~ 3e3 at k = 0.1 h/Mpc.
- The window is about 180-310 km/s, for low-mass cells only, at the primary k. It is empty at k = 0.3 h/Mpc, and no single
  s serves all masses.
- Bounds (all PROVISIONAL, from memory):
  - GW170817 fixes c13 ~ 0. The law does not touch the tensor speed: a[u] has no transverse-traceless part at linear
    order.
  - PPN allows the forced c14 = 0. BBN allows the window's c2 by 5 orders.
  - Cherenkov: see A2. It is not a kill on this lane's information, and not a pass either.

**Q2.** Yes: from p = 0 on FRW, d^2 p/dt^2 = -(s^2/2) grad(4 pi G rho). The cold part's own density gradient sources
it too. The run reaches 0.9 p_law at x = 4 by sigma tau = 5.1.

**Q3.**
- Standing costs the frame E0 ~ 2 M_b v_f^2 inside R_k, independent of s. It goes into spin-0 aether waves. They cannot
  run ahead into the geodesic region (c_S -> 0 as p -> 0), so they ride outward with the standing front.
- When the front first reaches R_k almost none of E0 has left. By the age, 61-83 % has left (A1 run). The remaining
  17-39 % oscillates inside R_k (a held-but-ringing law).
- The cold part has no channel to u in C_u+ except gravity and the Q4 key. OUT1's no-outlet result stands for it. In C_u+
  the cold part does not need to stop, because the halo is the phantom.
- Momentum: not computed (spherical).

**Q4, point by point.**
- (i) Not distinct in effect. AKD1's ghost came from the clock's |delta A|^2. Here it comes from u's |delta a|^2 with the
  same weight, because the law's healthy term moved onto u with the same coefficient 1/(2K). Smooth keys: ghost from
  z 3400 down to z 11.6-71. Flat keys: W > 1 from z 1.4-1.5 at the cosmic mean density, a bound that holds for any shape.
  UV band wherever q >= 1.
- (ii) The back-reaction is real and decides the order. The frame can stand only where rho_d < 0.6-8 % of the law's
  phantom density. The background (0.03-0.19 %) allows it. Gathered dust (FLH1 M0, about 1) forbids it: dust that
  gathers first keeps the frame falling.
- (iii) If the frame stands first, the soft branch keeps the cold part to 0.0004-0.044 of demand against 0.345 / 0.215.
  It would pass, conditional on the ordering.
- (iv) Inherits Q1b. At the window's s the web's a[u] = 3-4e-4 a0 is below g_min, so the key stays stiff there.
- (v) Clusters: NOT EVALUABLE.
  - If the frame stands first, the cluster holds the law alone, +0.4675 / +0.4345 dex short.
  - If dust gathers first, (ii) keeps the frame falling: GR with the gathered cold part, no law. That is form B's hot
    branch in effect, but it is set by an ordering this lane did not compute.
- (vi) Fails H12 by (i).

**Q5, new constants and functions.**
- c1, c2, c3, c4: 4 constants. Two of them are set by exact cancellations: c13 = 0 (GW170817) and c14 = 0 (health). That
  leaves c2 = c123 (the speed s, tuned to ~1e-6) and c1 (spin-1, not graded; c_V >= c at a = 0 would need c1 >= 2).
- The key adds one function mu_K(|a[u]|/a0) with at least three numbers: mu_hi >= the W1 lines, mu_lo <= the KiDS
  ceiling, and a switch scale between 4e-4 a0 and g_min ~ 1e-2 a0.
- Total: 4 constants (2 tuned to zero) + 1 function with >= 3 numbers, on top of kappa, X and Lstar.

## 5. New against the record

- A2: the law's Legendre term is an Einstein-aether c14 equal to 2 at zero acceleration, the GR pole of the spin-0
  kinetic coefficient. It forces c14 = 0 exactly (H-line table) and makes FRW strongly coupled. The record had no aether
  kinetic terms (INVENTORY.md section 3; FLH1 RESULT.md:68-71 named C_u+ "Not computed").
- A1 lifts FLH1 L4 (FLH1 RESULT.md:61-67): c123 sources P.
- A central gradient catastrophe of u itself, at 8.6 r_M / s for b = 1 r_M (84 for b = 3). This is the clock's fold
  (handoff Part 1, section 1.5) transferred to the second frame.
- The mode-speed window with numbers, and its closure at the strict web scale.
- The frame-acceleration key closed three ways: AKD1's R carried over (closure_2026_11_10/AKD1_acceleration_keyed_dust/RESULT.md:8-21), a shape-free W bound, and a UV band.
- The ordering criterion rho_d / rho_law < 0.6-8 % (Q4 ii).

## 6. Checks

- KA1: L4 reproduced (sympy).
- KA2: FLH1 M1 caps 2.80-21.46 / 2.22-16.99 against 2.80-21.46 / 2.22-16.98.
- KA3: AKD1 R(3400) 3.896e14 / 4.218e14 and z_x 11.58 / 11.42.
- KA4: r_M(10.45) = 6.4783 kpc in SI.
- KA5: a static-law start stays static to 3e-13.
- KA6: L_web = 0.03677 on both footings.
- SI hand check: s_web = sqrt(3 x 0.3154 x 0.03677 / 0.3653) x 1000 km/s = 308.6. a_sun = (229 km/s)^2 / 8.2 kpc =
  2.073e-10 m/s^2. 4 pi G rho_d0 = 1.906e-36 s^-2.
- MUTATE twins:
  - MT1 (g_N sign flipped): KA5 FAILS, 3.4.
  - MT2 ((1+z)^2): KA3 FAILS, R 3.4e7.
  - MT3: 5 derive checks FAIL.
  - Outputs: `*_MUTATE.out/.json`.
- Convergence: the held-core and b = 3 runs change by <= 0.019 between N and 2N. The scaling in sigma is exact (0.000).
  The frozen run's fold moves 9.14 -> 8.62 -> 8.67 as dx halves.

## 7. Limits

- Newtonian, spherical, advection-free reduction. The v.grad v term of a[u] and the relativistic aether equations are
  not solved. A radial flow focuses on its centre by symmetry, so the central fold is the part most tied to spherical
  symmetry (as AN1 noted for the clock).
- Baryons static; no cold part in the front runs.
- The full-EA factor 2/((1-c13)(2+c13+3c2)) is attached to the reduced speed by hand.
- The gamma_L mapping gamma_L F'' = 2 pi G Lstar^2 follows OUT1 (out1_numbers.py:61). F'' = 1 for q >= 1 and 0 at FRW.
- The held core of A1 is imposed, not derived.
- The web line maps OQ1's uniform-F statistic onto a scale-dependent p/g_N through (1 + F x)^2. k_web is a choice
  (0.03-0.3 h/Mpc shown).
- Bounds B1-B5 are from memory, not re-read. The Cherenkov coupling in the IGM is not computed.
- Q4(ii) compares static energies; it does not evolve the race between dust infall and the front.

## 8. Compute and files

Total about 40 s of CPU: derive 0.3 s x 2, front 31 s (peak 65 MB), numbers < 1 s (peak 74 MB), MUTATE twins about 2 s,
plus about 2 min of scratch diagnostics (scratchpad, not kept). One process at a time, nice 19. Files: INVENTORY.md,
FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, aek1_derive.py/.out/.json (+ _MUTATE), aek1_front.py/.out/.json
(+ _MUTATE), aek1_numbers.py/.out/.json (+ _MUTATE), run_front.log, run_front_time.txt, run_numbers_time.txt,
run_commands.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
