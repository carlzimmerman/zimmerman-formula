# MBF1 RESULT: does form B keep its law for a body moving at constant velocity through its clock? (analytic part)

**Analytic verdict, in plain words.** A body that carries the clock charge it gathered (form B's held halo) keeps its law
when it moves at constant velocity through the cosmic clock. The reason is that the frozen weak-field system is exactly
Galilean invariant once the clock's Bernoulli constant is boosted along with it. The static held solution, moved with its
charge, is therefore an exact solution. The only things that break this are the cosmic charge streaming through the halo
and the mu_K Bernoulli offset. Over 10 Gyr they remove at most 3.5 per cent of the extra pull (1e10 Msun, 100 kpc,
600 km/s, mu_K = 0.1 per Mpc), and at most 1 per cent inside 30 kpc, on both footings. The record's linear result (X15)
and the reduced model's G_eff -> 0 (SHO30 / HSX2) say something else, and both are artefacts of linearising about a clock at rest that holds no charge: in that
expansion the charge is frozen in the clock frame at first order, so no carried halo can appear in it. They describe a
body that never gathered a halo. Such a body has no law even at rest: within 10 Gyr cosmic infall supplies 0.2 to 0.8 per
cent of the charge the law needs inside 100 kpc. What is **not** shown is that the law survives in hosted systems
(satellites, globulars, cluster members, the Sun). There the host's own held charge streams through faster than the
charge's sound speed. In the single-stream reading that folds (X10, X14). The host's pull also does not act on the
charge (X-D5 / T3), which is acceleration, not constant velocity.

MBF1 word readings, against the frozen lines of section 4 (the lead decides the lane word):
- **Isolated S1/S2, boosted held start, mu_K = 0 and 0.1 per Mpc, each footing:** f >= 0.966 at every graded radius
  (1-100 kpc) and speed up to 600 km/s. That meets LAW-SURVIVES-MOTION's f line, and the carried interior is steady at
  once. Strictly read, though, the frozen words give **NO STEADY STATE at the outer interface**. The cosmic stream meets
  the carried halo at Mach >> 1 (c_s at the halo edge R_h is 4-14 km/s), and a single-stream fluid folds there; X10
  found such folds at the front of a carried halo 1.1-2.0 Gyr after the start. The charge involved is bounded by the
  swept charge, so f >= 0.966 both before and after the fold. What I would write: LAW-SURVIVES-MOTION for the share,
  with the record's open single-stream fold question at the halo edge.
- **Unheld start (body entering a clock at rest):** f <= 0.016 at every speed, and the law is also absent at w = 0. In
  the frozen words that is LAW-LOST with v_t = 0, but it is halo assembly (rules 3, 5, 6), not motion. This start fails
  control C1 by construction, so I read it as **not a moving-body test**.
- **mu_K = 1e9 per Mpc: NOT EVALUABLE.** Line 47 is not law S at any graded radius ((mu_K r)^2 = 24 at 1 kAU and
  1e12 at 1 kpc). Its point-mass solution oscillates on about 1300 AU (onset 1000 AU for the Sun, 47,000-68,000 AU for
  galaxies), so there is no static law to compare a moving body against.
- **Hosted bodies at constant velocity (rows G6, G10a's group members, cluster members, the Sun): NOT EVALUABLE
  analytically.** The host charge swept per Gyr ranges from 0.07 times the body's own charge (globular at 100 kpc,
  10 pc) to 30 times (globular at 30 kpc, 100 pc), so in a single stream they fold within a Gyr. A multi-stream
  continuation would keep f within the host/own density ratio (0.00-0.32 inside the stated radii). The record leaves open
  what a fold means (X14).

Information only. No gate word moves and nothing is adopted. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled
(canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). The clock's cold component is cold dark energy, not a particle. MBF2's
folder was not read. Nothing here says the data favour the framework.

Commits: CANDIDATES d2f1c9d3a1 (alone, before any number); scripts, outputs and Lean c1ecc6d227; this RESULT, see git log.
Files: `mbf1_equations.py` (sympy, 16/16; MUTATE 6 fail, exit 1), `mbf1_estimates.py` (7/7; MUTATE 7 fail, exit 1),
`MBF1.lean` (exit 0, 8 theorems, axioms propext / Classical.choice / Quot.sound), `MBF1_MUTATE.lean` (exit 1, 8/8 fail),
`F_TABLE_ANALYTIC.tsv` (600 rows), `DEPARTURES.md`.

## A. Equations (`mbf1_equations.py` section A)

- **Bernoulli form (A1, sympy, 3D, residual 0).** With v_tau = -grad sigma, the dust's Euler equation
  D v_tau/Dt = -grad phi + grad Xi is identically the gradient of Xi = phi - sigma_t + |grad sigma|^2/2. It is not a
  separate equation.
- **The system is a dust with a conserved charge, held by an elliptic potential:**
  - continuity: d_t rho_tau + div(rho_tau v_tau) = 0 (the khronon equation at beta = 0; X15 S3's form with B = 0);
  - hold: 4 pi G rho_tau = div[(1 - mu(|grad Xi|/a0)) grad Xi] - mu_K^2 Xi. This fixes Xi from rho_tau alone
    (strictly convex: XC2 / XC5);
  - Poisson: lap phi = 4 pi G (rho_b + rho_tau);
  - Bernoulli: sigma_t = phi - Xi + |grad sigma|^2/2.
  Each charge element is a test particle in phi - Xi. In a held state Xi = phi + C, so every element is force-free there,
  ambient elements included.
- **Where gamma_L and P enter.** P is the hold flux, and D.P is the charge. The switched stiffness
  -(gamma_L/2)[(D.P)_+]^2 enters only through P's constitutive relation. In Fourier space it replaces M by
  M + gamma_L k^2/(4 pi G) = M + L*^2 k^2/2 in H4's chi, and it is off where D.P < 0. It is a function of the charge
  only.
- **Lines 53-56 confirmed.** The static held reduction gives line 47, and in spherical symmetry with mu_K = 0 it gives
  law S (C1_law_S).

**C4, the Galilean check (sympy, generic functions; Lean `galilean_xi`).** Under x' = x - w t,
sigma_lab = S(x - w t, t) - w.x + b t:
- Xi_lab - Xi_body = |w|^2/2 - b, so Xi is a Galilean scalar if and only if b = |w|^2/2;
- continuity is invariant;
- hold, Poisson and the stiffness contain only Galilean scalars;
- so the weak-field system is Galilean invariant, as H5 stated.
- **The static held solution, boosted together with its charge, is exact.** Boosting the whole clock is trivial. What
  matters physically is a body moving relative to a clock that is at rest far away. Three things break the exact boost
  there, and nothing else does (the stiffness does not break it):
  1. **Ambient charge at rest streaming through** (cosmic: 2.273e-27 kg/m^3, which is 5.41 Omega_b rho_crit; a host's
     held charge in hosts).
  2. **The Bernoulli constant with mu_K.** Sigma is single-valued, so Xi - phi inside a carried halo sits w^2/2 below
     the ambient value. The -mu_K^2 Xi term then adds a uniform charge mu_K^2 w^2/(8 pi G) (A4, Lean
     `bernoulli_offset`). At mu_K = 0 this is pure gauge.
  3. **Acceleration by a held host.** This is not constant velocity: the host's pull cancels on the charge (X-D5).
- **The far clock at rest is not a breaker.** Where there is no charge, sigma obeys a passive Hamilton-Jacobi equation
  and feeds nothing back.

## B. Linear order (`mbf1_equations.py` section B; Lean `share_identity`, `subsonic_carried`, `supersonic_lost`, `pole_is_dispersion`, `bare_G_limit`)

Linearising about charge rho_bar at rest, with the stiffness and mu_K, for a source moving at w (omega = k.w):

    G_eff/G = (1 - s)/(1 - s - q),   q = 1/(M + L*^2 k^2/2) + mu_K^2/k^2,   s = q omega^2/(4 pi G rho_bar)
    share kept  f_lin = (1 - q)/(1 - q - s);   pole 1 - q - s = 0  <=>  omega^2 = rho_bar(k^2/chi - 4 pi G)  (H4, exact)

Static: 1/(1 - q). At mu_K = gamma_L = 0 and M = 1 + x this is 1/mu(x), the law's linear response. Lean proves:
- if s <= (1 - q)/10, then 1 <= f_lin <= 10/9;
- if s >= 11(1 - q), then |f_lin| <= 1/10;
- as s -> infinity, G_eff -> G.

| setting | response | threshold speed | time to steady state |
|---|---|---|---|
| (i) empty space, clock at rest (X15) | G_eff = G for every k.w != 0. Charge frozen: d_t(d rho) = 0 at first order | none: all motion is "supersonic" | never: at O(M) the charge cannot gather or move |
| (ii) cosmic charge at rest, x = 0 | G_eff -> G; the law is not linearisable at x = 0 | w_t = sqrt(4 pi G rho_bar/2) L* = 0.654 / 0.690 m/s with the stiffness, 0 without | - |
| (iii) inside a held halo, body moving relative to its own halo (local WKB, k = 1/r) | f_lin as above, with rho_bar -> rho_ph(r) and M - 1 = x (across) to (1 + x)^2 - 1 (along) | c_s(r): see the table below | r/c_s: 1 Myr (1 kpc, 1e11) to 4.7 Gyr (100 kpc, 1e10) |

Thresholds of case (iii) (km/s; canonical / alt where they differ by more than 2 per cent). c_s is given across to
along; v_esc = sqrt(2GM/r) is Newtonian, from the baryons.

| M | r | c_s | v_c | v_esc | v_f = (GMa0)^(1/4) | r_cap(230 km/s) |
|---|---|---|---|---|---|---|
| 1e10 | 1 kpc | 285-1203 / 284-1107 | 214 | 293 | 105.6 / 110.7 | 1.63 kpc |
| 1e10 | 10 kpc | 72-112 | 116 / 121 | 93 | | |
| 1e10 | 100 kpc | 21-30 | 107 / 112 | 29 | | |
| 1e11 | 1 kpc | 924-11393 / 924-10378 | 658 | 927 | 187.7 / 196.8 | 16.3 kpc |
| 1e11 | 10 kpc | 256-523 / 253-498 | 251 / 257 | 293 | | |
| 1e11 | 100 kpc | 68-99 | 194 / 202 | 93 | | |
| halo edge R_h (2.5-4.6 Mpc) | | 4-14 | | | | |

How to read the table:
- c_s is not a threshold for losing the law. It is the speed below which a body moving relative to its OWN halo is
  followed at linear order. The carried state has no such relative motion.
- It is not sqrt(2GM/r), and it is not v_f. Inside 10 kpc it is about v_c; beyond, it falls well below v_c (about
  sqrt(x) v_c).
- c_s at R_h decides whether the ambient stream can flow into the halo smoothly. At every graded speed above about
  15 km/s it cannot.

**C3.**
- **X15 reproduced.** Case (i) gives the bare G. The static screened response is (L*^2 k^2 + 2)/(L*^2 k^2), which is
  X15's U_N. The flow through rho ~ r^-2 has the indicial polynomial (p - 2)(p + 1), which is X15's S3-1. All three
  checks have residual 0.
- **X15's reading corrected.** "At beta = 0 a moving source does not carry its hedgehog" is right at O(M), about a clock
  at rest that holds no charge. It is not the frozen theory's answer for an assembled halo: the carried state has
  v - v_clock = w, which is O(M^0) inside the halo, and the boosted static solution is exact (C4). So V3_FULL_PICTURE
  line 279 ("A22's a_P and K8's anisotropy hold only for a Sun at rest") is too strong. They hold for a Sun whose charge
  moves with it. What stays open for the Sun is the Galactic charge stream and its acceleration (section D).
- **H5's r_cap = 2GM/V^2 reproduced, with a correction.** It is the radius where an ambient element is bound by the
  body's Newtonian pull. That applies only to an unheld body (Xi ~ ambient), and even there it marks focusing, not
  capture: the PN dust has no dissipation. Inside a held halo, charge elements are force-free, so r_cap plays no role.

## C. C2, term by term (`mbf1_equations.py` C2 checks; `mbf1_estimates.out` section C)

SHO30's moving-source formula is reproduced from its two linear equations: G_eff/G = (1 + W)/(1 - W r), with
r = (2 + 3 lambda) v^2/lambda, and it goes to 0 as lambda -> 0+ (HSX2's G_eff -> 0).

The table switches on one simplification per row. The point is static extra pull W = 1, v = 230 km/s, k = 1/(10 kpc),
cosmic charge, canonical.

| step | model | G_eff/G | share f |
|---|---|---|---|
| 0 | form B PN, non-linear, halo carried with the body (C4 exact, no ambient) | 2 | 1 |
| 1 | drop the O(M^0) carried velocity: linearise about a clock at rest that holds no charge (X15, beta = 0) | 1 | 0 |
| 2 | add the cosmic charge at rest (case ii); s = 1.46e5 | 0.999997 | -3.4e-6 |
| 3 | SHO30 / HSX2 quadratic model with lambda K^2: lambda = 1e-2 / 1e-4 | 2.0002 / 2.024 | 1.0002 / 1.024 |
| 3' | same, lambda = 1e-6 (just past the pole at W r = 1) | -11.3 | -12.3 |
| 3'' | same, lambda = 1e-8, then lambda -> 0+ | -0.017, then 0 | -1.02, then -1 |

Each term, with its sign and size:
- **(a) Non-linear charge transport div(rho_tau v) with v = w carried.** This is in form B and absent from any quadratic
  action about a clock at rest. It carries the whole difference between f = 1 and f = 0, and it is the decisive term.
- **(b) The lambda K^2 kinetic term (2 + 3 lambda)/lambda z'^2.** SHO30 has it; form B does not (lambda = 0). For
  subsonic motion it carries the law. For supersonic motion it overshoots through the Cherenkov pole and turns X15's
  bare G (f = 0) into G_eff -> 0 (f = -1): it removes even the bare pull. So "G_eff -> 0" is a property of the
  lambda -> 0+ limit of that model, not of form B at lambda = 0, where the linear limit is G (the limits do not commute,
  as X15 found for beta).
- **(c) Background charge rho_bar.** It is in form B and absent from SHO30 (the clock carries no charge there). It sets
  a pole at H4's dispersion, with threshold 0.65 / 0.69 m/s on the cosmic charge. For the share it is negligible
  (-3e-6).
- **(d) The stiffness.** It raises c_s by L* k (case ii: from 0 to 0.65 m/s). It does not break C4.
- **(e) mu_K.** It adds the Bernoulli charge mu_K^2 w^2/(8 pi G). At 0.1 per Mpc that is at most 2.7 per cent of the
  extra pull (1e10, 100 kpc, 1000 km/s) and 0.003 per cent at 10 kpc. At 1e9 per Mpc there is no static law (section D).
- **(f) Model A's filter and lengths.** These are not in form B, so they are not used here.

## D. Non-linear steady structure and f(r, w) (`mbf1_estimates.py`; full grid in `mbf1_estimates.json`)

**Conditions for the law to survive:**
1. The charge was gathered with the body, so the body starts as a boosted held halo.
2. The ambient charge is dilute compared with the body's own phantom over the radii that matter, and not too much of it
   sweeps through.
3. There is no acceleration by a held host.
4. mu_K r << 1.

**Bounds used.** With all four conditions met, the boosted halo is exact up to these terms:
- eps_stream = rho_amb/rho_ph(r);
- eps_sweep = rho_amb w t pi r^2/M_ph(<r), with all swept charge piled inside r over t = 10 Gyr;
- eps_Bern from mu_K^2 w^2/(8 pi G).

f_bh = 1 - (sum) is a lower estimate. For the unheld start the charge is conserved and cannot be created, so
f_un = rho_amb (4 pi/3) r^3 (1 + r_cap/r)/M_ph(<r).

**f_bh, isolated (e = 0), canonical, by mu_K = 0 / 0.1 per Mpc.** The alt footing is within 0.005 of these values at
every cell, and slightly higher. x/N is the static extra pull over Newton.

| M | r (kpc) | x/N | w 46 | 230 | 370 | 600 | 1000 |
|---|---|---|---|---|---|---|---|
| 1e10 | 1 | 0.06 | 1.000 | 1.000 | 0.999 | 0.999 | 0.998 |
| 1e10 | 10 | 2.14 | 1.000 | 0.999 | 0.998 | 0.997 | 0.995 |
| 1e10 | 30 | 7.29 | 0.999 | 0.997 | 0.995 | 0.992 / 0.992 | 0.987 / 0.986 |
| 1e10 | 100 | 25.4 | 0.996 | 0.989 / 0.988 | 0.983 / 0.980 | 0.973 / 0.966 | 0.956 / 0.935 |
| 1e11 | 1 | 0.01 | 1.000 | 1.000 | 0.999 | 0.999 | 0.998 |
| 1e11 | 10 | 0.46 | 1.000 | 0.999 | 0.999 | 0.999 | 0.998 |
| 1e11 | 30 | 2.01 | 1.000 | 0.999 | 0.998 | 0.997 | 0.995 |
| 1e11 | 100 | 7.71 | 0.999 | 0.996 | 0.994 | 0.991 / 0.990 | 0.985 / 0.983 |

- With an external field of 0.01 a0 the bounds change by at most 0.013 (`mbf1_estimates.out`), but such a field is
  acceleration by a host, so the T3 caveat below applies.
- **Unheld start:** f_un <= 9.3e-4 at every cell with w >= 46 km/s. The largest value, 1.6e-2, is at 10 km/s (1e11, 100 kpc), where r_cap is large. At w = 0, 10 Gyr
  of infall brings in 6.3e8 / 6.3e9 Msun, against the 2.5e11-8.5e11 Msun the law needs inside 100 kpc (ratio
  0.002-0.008).
- **S2 (disc, Plummer).** C4 holds for any rho_b, so the boosted extended body is exact in the same way. The eps terms
  scale with M_ph(<r), which matches the point mass beyond a few scale lengths. Inside, eps_sweep is smaller still.
  These are not computed separately.
- **Steady state.** The carried interior is steady at once. A smooth steady single-stream inflow at the halo edge needs
  w below c_s(R_h) = 4.1-5.9 km/s (1e10) or 9.7-14.0 km/s (1e11), so at the graded speeds the stream folds at the edge
  instead (X10: 1.1-2.0 Gyr). The steady potential-flow branch of X15 S3 (relative flow ~ w r/R_h) exists only below
  that speed.
- **Clusters (own halo, cosmic frame, 1e14 Msun):** f_bh >= 0.995 at 1 Mpc and >= 0.977 at 3 Mpc, at 600 km/s, both
  footings.

**One solar mass, 1-100 kAU.**
- **With the stiffness as adopted.** Everything here is inside L* (21.7 / 22.9 pc), so the static extra pull is the
  hedgehog GM/L*^2: 5e-8 to 5e-4 of Newton. That is below 10 per cent at every radius, so the word lines do not apply.
  The hedgehog charge M/(2 pi L*^2 r) is about the same as the Galactic charge at the Sun (5.2e-22 / 5.8e-22 kg/m^3)
  near 10 kAU (ratio 1.1 / 1.4), and larger at planetary radii (ratio about r/(10 kAU)). Whether the Sun carries it
  changes G1 / G3 by at most the hedgehog's own size; the record says Cassini passes either way.
- **With the stiffness off (information).** Galactic field 1.778e-10, aligned scalar ansatz; f_bh with the Galactic
  stream at w and 10 orbits:

| r (kAU) | x/N (canonical) | w 10 | 46 | 230 | 370 |
|---|---|---|---|---|---|
| 1 | 0.015 | 1.000 | 0.999 | 0.997 | 0.996 |
| 3 | 0.103 | 0.999 | 0.996 | 0.982 | 0.971 |
| 10 | 0.362 | 0.986 | 0.937 | 0.684 | 0.491 |
| 30 | 0.499 | 0.55 | bound void | void | void |
| 100 | 0.524 | void | void | void | void |

  The alt footing is within 0.05. The Sun also accelerates at 1.778e-10, and its charge does not feel that (T3). The
  body's pull can drag its charge only inside r_t = sqrt(GM/g_ext) = 5.8 kAU. So with the stiffness off, the Sun keeps
  its law share only inside a few kAU.
- **mu_K.**
  - At 0.1 per Mpc the Bernoulli term is negligible at every graded radius, including kAU scales.
  - At 1e9 per Mpc, line 47 is not law S (section "verdict"). The static law is not a solution at the graded radii, and
    the Bernoulli charge would be 3.3e-8 kg/m^3 at 230 km/s. That is 1.5e19 times the cosmic charge, which signals the
    breakdown of the same term.

**Hosted, constant velocity (ambient = the host's held charge).** Ratios are given as host/own charge, then
swept/own per Gyr (canonical; alt within 5 per cent).

| case | r | host/own, swept per Gyr |
|---|---|---|
| satellite 1e9 at 50 kpc, 300 km/s | 1 / 3 / 10 kpc | 0.01, 0.60 / 0.07, 1.5 / 3.5, 8.4 |
| LMC-like 2.5e9 at 50 kpc, 320 km/s | 1 / 3 / 10 kpc | 0.00, 0.51 / 0.03, 1.0 / 1.0, 4.3 |
| dwarf 1e7 at 100 kpc, 200 km/s | 0.1 / 0.3 / 1 kpc | 0.00, 0.10 / 0.00, 0.22 / 0.03, 0.90 |
| globular 1e5 at 30 kpc, 250 km/s | 10 / 30 / 100 pc | 0.00, 1.5 / 0.00, 4.4 / 0.32, 31 |
| globular 1e5 at 100 kpc, 150 km/s | 10 / 30 / 100 pc | 0.00, 0.07 / 0.00, 0.16 / 0.00, 0.67 |
| cluster member 1e11 at 500 kpc, 1000 km/s | 3 / 10 / 30 kpc | 0.00, 0.41 / 0.03, 0.77 / 0.99, 3.1 |
| cluster member 1e10 at 300 kpc, 1500 km/s | 1 / 3 / 10 kpc | 0.00, 1.7 / 0.03, 3.7 / 3.9, 24 |

T3 drag radii r_t = sqrt(GM/g_ext), canonical / alt:

| body | r_t |
|---|---|
| 1e11 at 0.01 a0 | 122 / 111 kpc |
| 1e10 at 0.01 a0 | 39 / 35 kpc |
| satellite 1e9 | 2.3 / 2.1 kpc |
| LMC-like | 3.7 / 3.3 kpc |
| dwarf 1e7 | 0.34 / 0.31 kpc |
| globular at 30 kpc | 17 / 16 pc |

## E. Rows (frozen section 5)

Typical speeds: the Milky Way at 370 km/s against the CMB, satellites at 100-400 km/s, cluster members at
500-1500 km/s, the Sun at 230 km/s in the Galaxy.

| row | did the pass use a static solution of a body that moves relative to the clock? | change under the outcomes |
|---|---|---|
| G1 (Solar-System Q2) | yes: the Sun at rest in the Galactic clock; it moves at 230 km/s and accelerates | The deciding number stays between the screened value (3.6e-8 / 3.0e-8 of Park's line) and GR's; both pass. Not recomputed |
| G3 (PPN, planets) | yes, same | The hedgehog (2.9e-16 m/s^2 against the Mars line 1.4e-15) either stays or goes to GR (0); passes either way |
| G4, G5, G7, G8 | no: structural | motion does not enter (G5: the boosted solution keeps phi = psi at PN order) |
| G6 (outer globulars, L* floor) | yes: D10's static EFE solves of globulars at rest in the Galaxy; real speeds 100-400 km/s | Hosted, so NOT EVALUABLE here (fold plus T3; r_t of about 16-17 pc is about L*). If their charge is stripped they are Newtonian, which passes (O1: within delta chi^2 2.47 in all 18 D10 cells). The row then no longer fixes the fitted L* floor 21.68 / 22.85 pc, which could drop; not computed |
| G9 (leaf tilt against the alpha2 bound) | motion is its content | Carried halo: Galilean exact, so no preferred-frame term from it. Unheld / linear: GR, alpha1 = alpha2 = 0 at PPN order (X15). 1.7e-7 of the bound in either case |
| G10a, SPARC part (RAR rms 0.054) | yes: static solves of field galaxies moving at 300-600 km/s against the CMB | Carried: f >= 0.99 inside 30 kpc, so the shift is <= 0.004 dex against rms 0.054, unchanged. Group members: the hosted caveat. Unheld: no law even at rest |
| G11a (FAILS) | yes: isolated lenses out to about 1 Mpc | eps_stream at 1 Mpc is about 5 per cent (1e11) to 16 per cent (1e10); not a pass row |
| G12 | follows the other rows | unchanged while the rows above are |
| G13a | yes: clusters at 300-600 km/s against the CMB, members at 500-1500 km/s. Carl's decision of 2026-12-21 (3119a0be6b, after the frozen file) now reads it NOT DECIDED | The cluster's own carried halo: f >= 0.995 at 1 Mpc and >= 0.977 at 3 Mpc (shift <= 0.010 dex). Members' halos fold (hosted), but the charge is counted once (rule 5), so the cluster total only redistributes |
| G14 (CMB) | no: linear cosmology, where the charge is the dust and moves with the linear flows | motion does not enter |

## F. If the law is lost: the smallest change (information only)

**Isolated bodies that carry their charge do not lose the law**, so nothing needs restoring there. The hosted open cases
need two different things.

1. **A supersonic charge stream without a fold.**
   - X14's only surviving class is the beta term: window [2.0e-6, 1.0e-5] at mu_K = 0.1 per Mpc, c_A of 160-770 km/s.
     It works only below c_A, and X17 shows it makes small-scale growth too fast.
   - A lambda K^2 term needs lambda >= 9.2e-4 at 600 km/s and 0.01 a0. HSX1's growth bound is lambda <= 5.4e-6, where
     the clock's wave runs at only 160 / 151 km/s.
   - Neither fits, on the record's numbers.
2. **The host's pull acting on the charge (T3).** This is structural (alpha = 1, V3 section 4.1). The record's only
   escape is a separate cold field, and that brings back the double count in galaxies (V3 section 4.6).

## Controls

| control | result |
|---|---|
| C1: w = 0 recovers the static law | boosted held at w = 0 is the static solution; law S to 3.6e-16 / 3.0e-16; analytic reduction to line 47 |
| C2: SHO30 / HSX2's G_eff -> 0 recovered, and the difference located | reproduced; table in section C |
| C3: X15 and H5 reproduced or corrected | reproduced, with the readings corrected (section B) |
| C4: Galilean check | invariant with b = w^2/2; the three breakers are named |
| Independent check | MBF2, not read; the lead compares |
