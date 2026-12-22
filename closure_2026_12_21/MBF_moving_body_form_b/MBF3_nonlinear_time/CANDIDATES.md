# MBF3 (non-linear, time-dependent numerics): candidates, written before any script or computed number

Lane MBF3 of MBF (`../FROZEN_CRITERIA.md`, `../CARLS_DECISION_2026-12-21_MOVING_BODY_SOLUTION.md`). Information only:
this lane moves no gate word and adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings (canonical a0 = 9.3603e-11,
alt 1.1312e-10 m/s^2) are run and reported separately, never pooled. The clock's cold component is cold dark energy, not
a particle. Not blind to X15 / H5 / O1 / X8 / X10 / X14 (read before this file); blind to MBF1 and MBF2 (not read).

## 1. Formulation (from V3_FULL_PICTURE lines 47, 53-56; checked here by hand, re-checked by script)

Fields: lapse perturbation Xi, potential phi, clock charge density rho_tau with velocity v_tau = -grad sigma, baryons rho_b.

- Hold (line 54 with J_Y = mu - 1): div[(1 - mu(|grad Xi|/a0)) grad Xi] - mu_K^2 Xi = 4 pi G rho_tau. Same sign as Poisson.
- Poisson: lap phi = 4 pi G (rho_b + rho_tau).
- Clock charge: d_t rho_tau + div(rho_tau v_tau) = 0; D v_tau/Dt = -grad phi + grad Xi (the gradient of the definition
  Xi = phi - sigma_dot + |grad sigma|^2/2 with v_tau = -grad sigma). Baryon test particles: D v/Dt = -grad phi.
- Unknown count: given (sigma, rho_tau) at a time, Xi follows from the hold equation, phi from Poisson, then sigma and
  rho_tau advance. So the brief's "pressureless fluid plus elliptic hold" form is the system itself, not an approximation.
- Static held state: dust at rest needs grad Xi = grad phi, so Xi = phi + C. Subtracting hold from Poisson gives
  div[mu grad phi] + mu_K^2 (phi + C) = 4 pi G rho_b, line 47 (C absorbed into psi). So the static law is the held state,
  and rho_tau there is the law's phantom density (its flux (1 - mu)|grad Xi| = g - g_N < a0).
- Galilean boost (C4, by hand): x' = x - w t, v' = v - w, sigma' = sigma + w.x - (w^2/2) t gives Xi' = Xi and phi' = phi
  with every equation unchanged, mu_K term included. So the boosted held state with the clock moving with the body is
  an exact steady solution; the preferred frame enters only through the far boundary and the ambient charge.
- v3s stiffness: X8's form, a_tau += -gamma_L grad(rho_+), gamma_L = 4 pi G L*^2 / 2 (L* = 21.682 / 22.849 pc). It matters
  only where (L*/r)^2 is not small; on the galaxy grids (r >= 0.5 kpc) it is a 1e-3-level term (checked by one run with
  it on). For the 1 Msun case at 1-100 kAU (all inside L*) it is the screening and is kept on as adopted, off as information.

Ambient clock charge: uniform rho_bar = 5.41 Omega_b rho_crit (omega_b = 0.0224, so about 2.3e-27 kg/m^3), at rest in
the clock frame. Its uniform part is removed from both elliptic sources (the Jeans swindle: the uniform background is the
cosmology, not a local source); only rho_tau - rho_bar sources Xi and phi. Declared as a departure.

## 2. What the equations say before any number (expectations, to be tested, not assumed)

E1. **Zero-force identity.** In any held state Xi - phi = C, so every clock element, held or ambient, feels no force.
E2. **Multi-stream reading, held start (i):** the body's held charge at rest in the body frame plus a uniform ambient
    stream at -w is then an exact steady state (the ambient stays uniform because it feels no force, so it adds nothing to
    the sources). Expect f = 1 at every w and r to solver accuracy. This reading lets two clock streams share a point,
    i.e. sigma is multivalued: the foliation is broken there (what X10/X14 call a caustic).
E3. **Single-stream reading, held start (i):** one velocity per point cannot be 0 in the halo and -w far away without a
    transition; a pressureless stream has no force to decelerate it (E1), so the upstream side must cross (shell
    crossing at once, or as soon as a smooth irrotational start steepens). After crossing the literal theory has no rule;
    the lane continues with the viscosity (adhesion) solution of the Bernoulli/Hamilton-Jacobi equation for sigma (one
    velocity, kinked; mass collects on the kinks). Hand estimate: ram balance rho_ph v_f^2 = rho_bar w^2 moves the stripped
    front inward as r_f = r_eq exp(-w t / r_eq), r_eq = sqrt(sqrt(G M a0)/(4 pi G rho_bar)) ~ 2.5 Mpc (1e10) / 4.4 Mpc
    (1e11). Expect f >= 0.9 inside 100 kpc for w <= 600 km/s within 10 Gyr, and the front reaching tens of kpc only near
    1000 km/s for 1e10 Msun. If that is what comes out, the single-stream answer is "steady inside 100 kpc, but a crossing
    at the halo front", i.e. formally NO STEADY STATE for the whole clock with f near 1 where graded.
E4. **Unheld start (ii):** with no held charge the hold equation gives grad Xi = 0 (mu_K = 0), so phi is Newton (X15's
    bare-G statement, H5/O1's ownership statement). The charge must be gathered from the ambient. In the deep regime the
    charge's own pull cancels (net force on the charge -g_N + g_tau^2/(a0 - g_tau), O(g_tau^2) repulsive), so only the
    baryons' Newton pull gathers it; the held phantom inside 100 kpc of 1e11 Msun needs the ambient charge of a ~1.8 Mpc
    sphere, whose Newton infall time is ~1e2 Gyr. Expect f < 0.05 at every w, including w = 0, within 10 Gyr. If so, the
    unheld word is "the law is never assembled from today's ambient charge" (not a speed effect; no v_t exists).
E5. mu_K = 0.1 per Mpc changes the held state only beyond ~1 Mpc (static oscillation onset (r_M/mu_K^2)^(1/3) ~ 1 Mpc for
    1e11); expect no change of f inside 100 kpc. mu_K = 1e9 per Mpc: line 47 becomes a Helmholtz equation with
    oscillation length ~206 AU, so the static law is not a solution beyond (r_M/mu_K^2)^(1/3) (sub-pc for galaxies,
    hundreds of AU for the Sun); expect f undefined (static law absent): reported by a 1D static solve, NOT EVALUABLE
    for the moving question at that value.
E6. External field 0.01 a0 (galaxies) along the motion axis, and 1.778e-10 m/s^2 for 1 Msun: the held state boosted
    with a body on a prescribed constant w is again exactly steady (E1). A body in free fall instead accelerates away
    from its weightless held charge (X-D5 / O1 theorem W); outside this lane's constant-w set-up, stated, not graded.

## 3. Numerical method

- Body frame, axisymmetric about the motion axis z (body moves +z through the clock, so the ambient flows -z; upstream =
  +z, theta = 0). Spherical (r, theta) finite-volume grid, log-spaced in r, uniform in theta.
- Galaxy grid: r from 0.5 kpc to 20 Mpc; low resolution d ln r = 0.08, N_theta = 32; high d ln r = 0.053, N_theta = 48;
  box doubling r_out = 40 Mpc at low resolution. Solar grid: the same shape scaled, r from 0.3 kAU to 2000 kAU.
- Elliptic: conservative 5-point finite volume; Poisson with face coefficient 1; hold with face coefficient
  1/(1 + |grad Xi|_face/a0), Picard iterations with a sparse LU solve, warm-started; the held state is built with the same
  discrete operators so that the discrete held force is zero. Inner sphere r_in: a central point charge M_in (held part
  inside r_in, plus all charge that later flows in) sets the inner flux; outer sphere: monopole flux of all charge
  (Neumann), mu_K term making it unique; at mu_K = 0 the constant is pinned. Baryons: point mass (S1) or Plummer
  (S2, scale 3 kpc) analytic Newton potential added to phi; external field as a linear term on phi and Xi (held host).
- Clock charge: Eulerian, pressureless; density by donor-cell flux (conservative), velocity by upwind advection of v
  itself (v_t + v.grad v = F), which for a potential flow is the viscosity solution of the Bernoulli equation for sigma
  (the adhesion continuation after a crossing). Inflow at r_out on the upstream half at rho_bar, -w z-hat; free outflow
  elsewhere; absorbing inner sphere (mass added to M_in). Adaptive explicit step, CFL 0.4; fields re-solved every
  <= 2 Myr (galaxies). Multi-stream reading: two such fluids (held, ambient) that share the force and the sources.
- Crossing detector: a cell is flagged when the velocity converges along the flow by more than 0.25 w (or 50 km/s at
  w = 0) across one cell (a sticky shock in this scheme); first time and place recorded.
- Starts: (i) boosted held: held charge at rest in the body frame, ambient at -w; single-stream version: one velocity
  v = -grad(w z S(r)), S = r^2/(r^2 + r_eq^2), irrotational, near 0 in the halo and -w far away; (ii) unheld: no held
  charge, uniform ambient at -w everywhere at t = 0 (the body switched on).
- Observable: g = -d phi/dr at the graded r (1, 3, 10, 30, 100 kpc) at theta = 0 (up), pi (down), pi/2 (across) and the
  sin(theta)-weighted average; f = (g - g_N)/(g_static - g_N) with g_static from the held static solve on the same grid
  (and checked against the analytic simple-mu law, C1). Steady: |df/dt| < 0.01 per Gyr over the last 2 Gyr.

## 4. Controls

- C1: w = 0 held state reproduces g^2/(a0 + g) = g_N to 1 per cent per footing (mu_K = 0, isolated).
- C4: the boosted held state with no ambient stays steady (f drift < 0.01 over 10 Gyr); if not, the term is named.
- Mutation (written to `*_MUTATE.*`): drop the +grad Xi force on the charge (it then falls Newtonian): f must move.
- Convergence: graded points at two resolutions; box doubled once.

## 5. What each outcome would mean (lane-level reading; the lead decides the word)

- f >= 0.9 at all graded points up to 600 km/s in both readings for start (i): the law rides with a body that already
  holds its charge (LAW-SURVIVES-MOTION for that start), with any single-stream crossing reported as the caveat.
- f < 0.5 from start (ii) at every w, w = 0 included: the moving-body question is not about speed; the law needs a held
  charge that motion through today's ambient never supplies. Reported as a separate line, not as LAW-LOST-ABOVE-v.
- f between 0.5 and 0.9 or falling with w: LAW-WEAKENED / LAW-LOST-ABOVE-v with v_t per M, r, footing.
- A crossing inside 100 kpc before 10 Gyr in the single-stream reading: NO STEADY STATE with the time and f before it.
