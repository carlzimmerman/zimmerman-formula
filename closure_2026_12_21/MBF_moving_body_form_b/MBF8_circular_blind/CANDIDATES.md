# MBF8: blind 3-D solver for hosted bodies on circular orbits (CANDIDATES, before any script or number)

Lane MBF8 of the MBF circular addendum, the blind second solver. Information only; nothing is adopted; no gate word
moves; the hosted rows keep their static grading. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled. The
charge is cold dark energy, a gravitating field component, never a particle.

## 0. What this lane read, and what it saw by accident

Read, as allowed: `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 25-60; the circular addendum sections C2 to C6
(not C1); the hosted addendum H2, H3 and the H5 "Observables" subsection; `FROZEN_CRITERIA.md` section 1.

Not read: any MBF1 to MBF7 file, RESULT.md, RESULT_HOSTED.md, U1, KSD1, MVS1.

Seen by accident, stated so the lead can judge the blindness:
- the session's memory index carries one-line summaries of earlier MBF lanes (the hosted word on record for the radial
  plunge, and that a single clock behaves differently from streams in the moving-body lane). No numbers of those lanes
  were used, and none is in this file;
- a `git log` of the parent folder (meant for this folder) printed the commit messages of the MBF7 and MBF12
  CANDIDATES. They describe the open lane's method (a spherical grid with the polar axis along the push) and an MBF9
  co-falling start. No MBF7 number exists in them. This lane's method below was chosen before that log was printed
  and differs from it (Cartesian, stretched, half-space).

## 1. Equations (from the action, weak field, mu_K = 0)

Lines 53-56: Xi = phi - d_t sigma + |grad sigma|^2/2; 4 pi G rho_tau = div[(1 - mu(|grad Xi|/a0)) grad Xi] (the hold
equation, J_Y = mu - 1); lap phi = 4 pi G (rho_b + rho_tau); D v_tau/Dt = -grad phi + grad Xi; D v_b/Dt = -grad phi.
mu(x) = x/(1 + x). The stiffness gamma_L and L* do not enter lines 53-56 and are not used. mu_K = 0.1 per Mpc adds
mu_K^2 Xi, about 1e-16 of the hold source at these sizes; it is stated, not run.

Derived forms used by the code:
- Held static state: v_tau = 0 gives Xi = phi + C, and then div[mu(|grad phi|/a0) grad phi] = 4 pi G rho_b (AQUAL),
  rho_tau = div[(1 - mu) grad phi]/(4 pi G). This is S-EFE when grad phi -> g_ext n at large distance.
- The charge's potential V = phi - Xi. Subtracting the hold equation from Poisson:
  lap V = 4 pi G rho_b - div[mu(|grad Xi|/a0) grad Xi]. So, given the charge, Xi comes from the hold equation and V
  from one Poisson solve; the force on the charge is -grad V (plus the frame's push). In the held state V = 0.
- Single clock: v_tau = -grad sigma. Then D v/Dt = grad(Xi - phi) is the identity of Xi's definition, i.e. the
  Hamilton-Jacobi equation s_t + |grad s|^2/2 + V = 0 with s = -sigma, v = grad s. Many streams: each stream obeys
  D v/Dt = -grad V, all streams source the one hold equation and Poisson.

## 2. Frame and its equivalence with the co-rotating problem (derivation the lane writes out)

Inertial frame of the host, host field locally uniform (switch T off, stated): grad phi_host = grad Xi_host = g_ext n,
n the unit vector from the host to the body. The body's baryons fall: X'' = -g_ext n(t). The host's held charge feels
-grad phi_host + grad Xi_host = 0.

Body-centred, non-rotating frame x' = x - X(t), v' = v - X': the charge obeys dv'/dt = -grad V + g_ext n(t). The hold
and Poisson equations have no time derivative and are Galilean scalars, so they keep their form; the boundary data
carry grad Xi, grad phi -> g_ext n(t). For a single clock, s'(x', t) = s(x' + X, t) - X'.x' - Int |X'|^2/2 dt gives
s'_t + |grad s'|^2/2 + V - g_ext n.x' = 0. The host's charge moves at -X' = -w t(t), with t(t) the unit vector of the
body's motion.

Circular orbit: X = R_GC (cos Omega t, sin Omega t, 0), Omega^2 R_GC = g_ext, w = Omega R_GC, so n(t) = (cos Omega t,
sin Omega t, 0) and t(t) = (-sin Omega t, cos Omega t, 0).

Equivalence: let x' = Rot(Omega t) y, the frame that rotates with the orbit about the body's centre. For any vector
field, d^2x'/dt^2 = Rot[y'' + 2 Omega z x y' + Omega z x (Omega z x y)], so in y the equation of motion reads
y'' = -grad_y V + g_ext x_hat - 2 Omega z x y' + Omega^2 (y - (y.z) z), i.e. push P (= Omega^2 R0 x_hat), Coriolis K and
centrifugal gradient C, all on, with the host field along x_hat fixed. This is the co-rotating problem of C2 with P, C
and K on. The host stream -w t(t) becomes -Omega z x (R0 x_hat), and the rotating frame adds -Omega z x y, which is the
stream of C2. Fields are scalars and the boundary data rotate with the frame, so the elliptic part is unchanged.
Mirror symmetry Omega -> -Omega is y -> -y in this frame (C-C4).

A drift identity used by the code: u(t) = Int_0^t g_ext n dt' = w [t(0) - t(t)]. The host stream is -w t(t) =
u(t) - w t(0): constant relative to the uniform drift u. The code writes the charge velocity as u(t) + grad s~ (single
clock) or integrates particles directly (many streams).

## 3. Discretisation

- **3-D Cartesian, stretched, body-centred**, tensor grid with uniform cells h0 near the body growing geometrically to
  the box edge. Cell-centred finite volumes; the face flux uses the two-point normal gradient and the tangential
  components averaged from the neighbouring cells' centred gradients (the usual AQUAL face stencil).
- **Half space z >= 0** with mirror (zero-flux) conditions at z = 0. The orbit plane is an exact mirror plane of the
  body, the push, the stream and the boundary data, so this is not a reduction of the physics. Everything else is full
  3-D, no Fourier truncation.
- **Outer boundary**: Dirichlet. Xi on the box faces = g_ext n(t).x plus the linearised far field of the body in the
  external field, -G M_b / (mu_e sqrt((1 + L) r_perp^2 + r_par^2)), L = 1/(1 + x_e), axis along n(t); the same formula
  sets S-EFE's phi. V = 0 on the faces. Doubled-box run checks this.
- **S-EFE**: AQUAL solved by Newton-GMRES with a geometric multigrid preconditioner; rho_tau then follows from the same
  discrete fluxes, so Xi = phi solves the discrete hold equation and V = 0 to the solver tolerance (exactly held).
- **Each time step**: the hold equation for Xi by Newton-GMRES (matrix-free Jacobian, analytic linearisation of the
  face flux) with a multigrid V-cycle on the 7-point operator of the flux's normal derivative as preconditioner; then
  V by one Poisson solve (multigrid-GMRES). Heavy kernels in C (compiled here, called from Python).
- **Many streams (MS)**: one tracer of signed charge per mobile cell, at rest at the cell centre at t = 0, cloud-in-cell
  deposit and force interpolation on the stretched grid; kick-drift-kick leapfrog. One tracer per cell at its centre
  reproduces S-EFE's density exactly at t = 0.
- **Single clock (SS)**: s~ and rho on the grid; first-order Godunov Hamilton-Jacobi update (viscosity solution) with
  p = u + grad s~, then upwind conservative continuity with the new face velocities (Euler-Cromer order, stable for the
  charge's plasma-like oscillation). The sticky bracket is not run.
- **Time step**: dt = min(0.5 / omega_p,max, CFL 0.4, a fraction of the plunge time), omega_p^2 = 4 pi G |rho|
  [(1 + x)^2 - 1] the charge's fastest oscillation (V3_FULL_PICTURE line 60 at gamma_L = mu_K = 0), over mobile cells.
- **Bodies**: the wide binary is a 1.5 Msun point mass whose mass sits in a compact kernel inside the held core
  (exactly a point mass outside it). **Held core (this lane's own): r_c = 0.25 r_M**, r_M = sqrt(G M/a0). Inside r_c the
  charge is held at its S-EFE values and moves with the body; mobile charge that reaches r < r_c is absorbed and
  counted. **Smaller core: 0.15 r_M** (wide binary, canonical, MS, on the finer grid, with the standard core also on the
  finer grid so the core and the resolution are separated). Pal 4 is a rigid Plummer sphere, a = r_h = 15.9 pc,
  M_b = 1.53e4 Msun, no core (its field is weak everywhere).
- **Host stream density rho_G** (SS stream runs and the one MS stream run only): the QUMOND-form phantom density of a
  stated Milky Way baryon model, the bulge and disc of Bovy's MWPotential2014 (power-law bulge 0.5e10 Msun taken as a
  point mass at these radii; Miyamoto-Nagai disc 6.8e10 Msun, a = 3.0 kpc, b = 0.28 kpc), at the system's place, per
  footing. In the field solves the host's uniform held background is subtracted (T off).
- **SS with the stream**: initial clock at rest in the box (S-EFE charge plus rho_G), the host's clock enters through
  the upstream face at the stream's velocity; the shock this makes is the viscosity solution. Fields are refreshed at
  a time step set by the charge's own dynamics, not by the stream's CFL step (the stream's kinematics dominate; stated).
- **MS with the stream** (wide binary, canonical): the stream's charge is linear in this regime (its density change is
  tiny against rho_G and it crosses the body much faster than t_f), so its steady linear response
  (w d_y)^2 drho = rho_G lap V, integrated from the upstream face, is added to the charge each step; its share is
  reported. Stated as the method, with the size check printed.

## 4. Observables (C5, H5)

f_EFE(r) = Q(<r)/Q_EFE(<r) by sphere-summed charge (= Gauss flux), Q_EFE from this lane's S-EFE; f_iso(r) against the
isolated law, exact for spherical bodies: g = [g_N + sqrt(g_N^2 + 4 g_N a0)]/2, Q_iso(<r) = r^2 (g - g_N)/G. Q includes
the held core. Settled: |delta f_EFE| <= 0.02 over the last plunge t_f, or f_EFE < 0.05. t_f: first time f_EFE < 0.5
at the graded radius. r_s: radius beyond which f_EFE < 0.5 (on a radial list; reported as "set by the core" when
r_s < 2 r_c). Words per C5. The static extra pull over Newton at each graded radius is printed (the 10 per cent
filter of the lane words).

## 5. Run list

Inputs (H3, C3): wide binary 1.5 Msun at 5, 10, 20 kAU, g_ext = 1.778e-10 m/s^2 on both footings, R_GC = 8.2 kpc;
Pal 4 at r_h and 2 r_h, x_e = 0.092 canonical / 0.084 alt, R_GC = 104.1 kpc. a0 = 9.3603e-11 (canonical),
1.1312e-10 (alt). Omega, P, w printed by the code. Pal 3 and Draco are not in this lane's brief (stated as not run).

1. Plunge, C-C1 (Omega = 0, push fixed): {WB, Pal 4} x {canonical, alt} x {MS; SS stream off; SS with the stream along
   the push at H3's w_rel (229.8, 152 km/s)} = 12 runs.
2. Circular, physical rate: the same 12 with the turning push; the SS stream is -w t(t) at w = Omega R_GC; plus MS
   with the stream, WB canonical = 13 runs.
3. Controls: C-C3 static (WB and Pal 4, canonical, MS); mutation twin of C-C3 (MBF8_MUTATE=1, outputs *_MUTATE.*,
   WB canonical); C-C2 push off with the boundary turning (WB canonical MS); C-C4 mirror at the physical rate (WB
   canonical MS) and at N = 6 (paired with the boost).
4. Boost: Pal 4, canonical, MS, Omega_b with P_b = 6 t_f of this lane's MS plunge, push size g_ext, host field
   uniform, >= 3 P_b or until gone; and its mirror.
5. Convergence: finer grid (WB 10 kAU and Pal 4 r_h, canonical, MS), doubled box (WB canonical MS); smaller core.
Run length: until gone and settled, else at least 5 plunge t_f.

## 6. Budget

Shared machine: at most 4 processes at once, each under `nice -n 10`, <= 4 GB, about 90 minutes; about 4 hours of wall
time in all. Standard grid about 64 x 64 x 32 cells; finer about 96 x 96 x 48. If the budget runs short, the order of
priority is: controls C-C3 and mutation, physical runs, plunge, convergence, boost, mirror at N = 6, C-C2. What is
not run is listed in RESULT.md.
