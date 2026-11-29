# AEK1 FROZEN CRITERIA: C_u+, Einstein-aether kinetic terms on the law frame (2026-11-29 UTC)

Scratch theory lane, untracked. Written after INVENTORY.md and before any script or graded number. Not blind (INVENTORY.md
section 4 lists the hand expectations). Cold dark energy is a gravitating field component, never a particle. Footings
canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not theory closed. CANDIDATE is
never a result. Owner approved a lane that adds constants to the action.

## 1. The construct (fixed here)

C_u+ = FLH1's C_u (FLH1 RESULT.md:48-49) plus Einstein-aether kinetic terms for u, normalised like the record's R/(4K):

    L/sqrt(-g) = C_u  -  (1/(4K)) [ c1 nabla_a u_b nabla^a u^b + c2 (nabla_a u^a)^2 + c3 nabla_a u_b nabla^b u^a - c4 a_a a^a ]

Question 4 adds one function: mu_K -> mu_K(|a[u]| / a0) (stiff where u falls, soft where u stands).

## 2. Method (fixed here)

- Newtonian reduction, sympy: fields Phi (GR term -(1/8 pi G)|grad Phi|^2 - rho Phi), u's tilt velocity v (u = (1, v/c)),
  a = dv/dt + grad Phi (advective term dropped, stated as a limit), P auxiliary and eliminated (gamma_L kept only where
  stated), the c_i terms reduced to c14 |a|^2 / (16 pi G) and c123 c^2 (div v)^2 / (16 pi G) for the spin-0 (curl-free)
  sector. Lemmas to derive (each with sympy residuals):
  - A1: u's equation with the c_i; with c123 = 0 it must reduce to FLH1 L4 (homogeneous in P) [KA1].
  - A2: spin-0 kinetic coefficient and speed with the GR constraint, for an effective acceleration coefficient C:
    claim K_0 = 2C/(2 - C), c_S^2 = c123 c^2 (1 - C/2)/C, and C = c14 + c14_law with c14_law(tangent) = 2 (a0/(a0+a))^2.
  - A3: the conserved energy of the reduced spherical system and its static minimum (the law).
  - A4: the web ratio p / g_N in linear theory with the a^3 measure (Hubble term m = 2 derived; m = 1, 3 reported).
- Spherical 1D run (`aek1_front.py`): dimensionless x = r/r_M, tau = t v_f / r_M, sigma = s / v_f (s = sqrt(c123) c),
  Plummer baryons with scale b = 1 r_M (primary) and 0.3 r_M (reported), start v = 0, p = 0 (u geodesic at turnaround),
  baryons static. Standing time at x: first tau with p(x) >= 0.9 p_law(x). Convergence: N and 2N; energy drift reported.

## 3. Published bounds used (from memory, PROVISIONAL, not re-read tonight)

- B1 GW170817 + GRB 170817A (Abbott et al. 2017, ApJL 848 L13): -3e-15 <= c_T/c - 1 <= 7e-16; c_T^2 = 1/(1 - c13) gives |c13| <~ 1e-15.
- B2 PPN (Foster & Jacobson 2006; with c13 = 0, Oost, Mukohyama & Wang 2018, PRD 97 124023): alpha1 = -4 c14, |alpha1| <~ 1e-4 (lunar laser ranging), |alpha2| <~ 1e-7 (solar spin); allowed 0 <~ c14 <~ 2.5e-5, c14 <~ c2 <~ 0.095.
- B3 BBN (Carroll & Lim 2004, PRD 70 123525): G_cosmo / G_N = (1 - c14/2)/(1 + (c13 + 3 c2)/2), |G_cosmo/G_N - 1| <= 1/8, so c2 <= 0.0952 at c13 = c14 = 0.
- B4 gravitational Cherenkov (Elliott, Moore & Stoica 2005, JHEP 0508:066): high-energy cosmic rays exclude subluminal modes, (1 - c_mode) <~ 1e-15, unless the mode's coupling combination is below ~1e-30 (exact combination not recalled).
- B5 health (standard Einstein-aether): positive energy and no gradient instability need the spin-0 kinetic coefficient and c_S^2 positive.

## 4. Numeric lines and outcome words (both footings, never pooled)

Q1 the frame's joint.
- H-line: a bare c14 is allowed only where the spin-0 sector is well posed both around FRW (a = 0) and in standing regions (a up to the Solar System), with the gamma_L term included where q >= 1.
- Galaxy line (1a): s >= s_gal(cell), the s at which the front reaches x_k by tau_dyn = x_k / V(x_k) (V the law's circular speed); generous line: by the age of the universe at the cell's z (13.8 / 10.4 Gyr).
- Web line (1b): p / g_N <= L_web = F_web (sqrt(r1) - 1) = 0.00481 x 7.6454 (canonical) / 0.00435 x 8.4532 (alt) at k = 0.1 h/Mpc, z = 0.25 (SV5's lowest redshift); strict k = 0.3 h/Mpc; lenient k = 0.03 h/Mpc. Hubble term m = 2.
- Window: s_gal <= s <= s_web. Then B1-B5: the spin-0 speed must be >= c at the solar circle (a = (229 km/s)^2 / 8.2 kpc) and in the IGM, with c2 <= 0.0952.
- Words: WINDOW (CANDIDATE) only if some s passes the galaxy line (tau_dyn) and the web line (primary k) in at least one cell AND passes B1-B5 AND the H-line. EMPTY otherwise, naming the first line that kills it. NOT EVALUABLE if the run's standing time changes by more than 20 % between N and 2N or energy drifts by more than 1e-2.

Q2 law switch-on from FRW.
- WINDOW (CANDIDATE) if A1 gives d^2 p/dt^2 != 0 at p = 0 with a baryon gradient and the run reaches 0.9 p_law somewhere; EMPTY if u's equation stays homogeneous in P; NOT EVALUABLE as in Q1.

Q3 energy of standing (outlet).
- E0 = energy the frame must shed from the geodesic start to the static law (A3), in M_b v_f^2 and in J per cell. f_out = fraction of E0 outside x_k. WINDOW if f_out >= 0.9 by the age at the line's s; EMPTY if below; NOT EVALUABLE if energy drift > 1e-2. The dust's channel to u (coupling term) reported separately.

Q4 the frame-acceleration key (TEST, not confirm).
- (i) distinct from AKD1: CLOSED (fails) if the key's quadratic term on u has the AKD1 weight R > 1 at z 3400 or 1100 for g_c anywhere from AKD1's g_c up to the web-galaxy switch 1e-2 a0. Flat-at-zero shapes: the mean-value weight W reported.
- (ii) back-reaction: the frame stands only where its static energy gain exceeds U1's dust cost; line: rho_d / rho_law at R_k below the crit ratio derived; graded with the gathered dust of FLH1 M0 (0.66-1.11 of demand) and the background (FLH1 RESULT.md:91).
- (iii) gathered cold mass inside R_k with mu_in = KiDS ceiling 1.00 / 0.765 per Mpc and zero point r_ta, against 0.345 / 0.215.
- (iv) forest and web: inherit Q1b and require a[u]_web <= g_c.
- (v) clusters: law alone +0.4675 / +0.4345 dex short; NOT EVALUABLE unless the order of events can be computed.
- (vi) health rows H1-H14 as reached.
- Word: WINDOW (CANDIDATE) only if (i)-(iv) all pass; EMPTY if any fails; NOT EVALUABLE otherwise.

Q5 count of new constants and functions: stated.

Lane word: WINDOW (CANDIDATE) only if Q1, Q2 and Q4 are WINDOW; EMPTY if Q1 or Q4 is EMPTY; NOT EVALUABLE otherwise.

## 5. Known answers and MUTATE twins (separately named outputs)

- KA1 c123 = 0 reproduces FLH1 L4 (u's equation homogeneous in P) (sympy).
- KA2 FLH1 M1 caps (zero point r_ta): 2.80-21.46 / 2.22-16.98 per Mpc, 1 %.
- KA3 AKD1 R(z 3400) = 3.90e14 / 4.22e14 and z_x 11.59 / 11.42, 1 %.
- KA4 SI: r_M(10.45, canonical) = 6.4783 kpc from G, M_sun, kpc.
- KA5 static law in the run: start at p = p_law, v = 0 stays within 1e-6 (relative) for tau = 50.
- KA6 OQ1: F_web (sqrt(r1) - 1) per footing from 74.7424 / 89.3630.
- MT1 (run): g_N sign flipped; KA5 must FAIL. MT2 (numbers): AKD1's (1+z)^3 replaced by (1+z)^2; KA3 must FAIL.
  MT3 (derive): GR coefficient 1/(4 pi G) in place of 1/(8 pi G); A2's c14_law = 2 identity must FAIL.

## 6. Priors (frozen)

| question | WINDOW (CANDIDATE) | EMPTY | NOT EVALUABLE |
|---|---|---|---|
| Q1 | 0.15 | 0.75 | 0.10 |
| Q2 | 0.70 | 0.20 | 0.10 |
| Q3 | 0.35 | 0.45 | 0.20 |
| Q4 | 0.05 | 0.80 | 0.15 |
| lane | 0.05 | 0.80 | 0.15 |

## 7. Compute

One process at a time, nice 19, < 1 GB, a few minutes per run. Nothing downloaded. Any change after this file: AMENDMENTS.md, POST HOC.
