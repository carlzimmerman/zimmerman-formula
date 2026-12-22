# MBF7 circular numerics: CANDIDATES (committed alone, before any script or number of this lane)

Open lane MBF7 of the circular addendum (`../FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md`, C7). It follows C2-C5 of that file
and, where it is silent, `../FROZEN_CRITERIA_HOSTED_ADDENDUM.md` and `../FROZEN_CRITERIA.md` section 1. Information
only: it adopts nothing and moves no gate word; the hosted rows keep their static grading. kappa = 1/2, 5.41 and L* are
FITTED. Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are run separately and never pooled. The clock's
charge is cold dark energy, a gravitating field component, never a particle. Nothing here says the data favour the
framework.

## 1. Equations and frame

Equations: `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 47 and 53-56, mu_K = 0 (graded), as MBF5:
- hold: div[(1 - mu(|grad Xi|/a0)) grad Xi] = 4 pi G (rho_tau - rho_unif);
- Poisson: lap phi = 4 pi G (rho_b + rho_tau - rho_unif);
- charge, per stream: d_t rho + div(rho v) = 0, Dv/Dt = grad(Xi - phi) + P + C + K;
- static EFE held state (S-EFE start): line 47 with grad psi -> g_ext far away; held charge = the discrete phantom of
  that solution on the same stencil (MBF5), so grad(Xi - phi) = 0 in the discrete held state.

Frame (C2): co-rotating with the orbit, origin at the body's centre, x from the host to the body, z along Omega,
y = direction of motion. Scaled units of MBF5 (G = M = a0 = 1; r_M = sqrt(G M / a0), v_M = (G M a0)^(1/4),
t_M = r_M / v_M).

Switches (each a flag of the run):
- **P** (push): the uniform force g_ext x-hat on every element of charge, applied analytically (exact uniform force);
- **C** (centrifugal gradient): Omega^2 (x - (x.z) z), analytic at cell centres;
- **K** (Coriolis): -2 Omega z x v, applied each step as an exact rotation of the velocity by -2 Omega dt about z
  (norm-preserving; no explicit-Euler growth);
- **T** (host tide / field gradient): NOT carried. The host field is uniform over the box (as MBF5). Carrying T would
  need the host's own held charge distribution across the box consistent with a non-uniform host field, which the
  MBF5 machinery does not have. Stated as missing; the boost-scan N = 20 run with T on is therefore not run.
- The host's pull on the charge cancels exactly (Xi_host - phi_host = const, X-D5 / T3): only the body part of
  grad(Xi - phi) acts. The host's field enters the hold and Poisson solves only through the outer Dirichlet value
  g_ext x on both Xi and phi (MBF5).

Baryons: rigid and at rest at the origin (stated; the host's tide and the centrifugal gradient on the baryons are
therefore not included). Clusters and Draco: Plummer, a = r_h (H3). Wide binary: point mass with MBF5's rigid held core
r_in = 0.3 r_M (graded set-up), core scan 0.15 and 0.1 r_M at the wide binary, canonical, MS, physical rate
(information only; compared with MBF5's plunge runs at the same cores).

Orbit (C2): Omega = sqrt(g_ext / R_GC), P = 2 pi / Omega, w = Omega R_GC, per system and footing, printed by
`mbf7_systems.py` in physical and scaled units. The stream speed of the physical runs is w = Omega R_GC (C2); H3's w_rel
is not used (its wide-binary single-stream sensitivity is optional and is run only if the budget allows).

## 2. Solver: MBF5's core copied and extended to 3-D

`mbf7_core.py` is a copy of `../MBF5_hosted_numerics/mbf5_core.py` (never edited there), extended:

- **Grid.** Spherical (r, theta, varphi), log-spaced in r as MBF5; the polar axis is x (the push), so with P alone
  (rotation off) the problem is exactly MBF5's axisymmetric one. varphi is measured about x from +y (varphi = 0) towards
  +z; nphi cells, periodic. With nphi = 1 every array, volume and face area reduces to MBF5's (Delta varphi = 2 pi);
  nphi = 1 must reproduce MBF5's numbers (checked against MBF5's stored runs). Production: MBF5's "xlo" (dln r = 0.12,
  24 theta cells) with nphi = 8 (full 3-D; azimuthal content up to m = 4). No Fourier truncation is used, so no
  reduction is claimed in angle.
- **Elliptic solves.** The same finite-volume 7-point stencil in 3-D (radial, theta and varphi faces; the tangential
  gradient in the coefficient c(|grad Xi|) uses all three components). Poisson (constant operator): one sparse LU,
  reused every step. Hold (non-linear): MBF5's chord iterations with the last factorisation first; if they stall,
  GMRES on MBF5's approximate Jacobian preconditioned by the last factorisation (warm start, line search as MBF5);
  a fresh factorisation only if GMRES stalls. Tolerances as MBF5 (relative residual 1e-11; failure above 1e-6 is
  "hold solve lost" and ends the run, recorded with its time).
- **Charge streams.** Pressureless, kick-then-drift with adaptive CFL as MBF5 (CFL includes the varphi direction,
  h_varphi = r sin(theta) Delta varphi). Velocity carried in cylindrical components about the polar axis (v_x, v_varpi,
  v_varphi), advected by MBF5's first-order upwind scheme, with the basis-rotation (curvature) terms applied as an exact
  rotation of (v_varpi, v_varphi) by v_varphi dt / varpi; across the axis the ghost is the cell at varphi + pi with the
  basis sign flips (for nphi = 1 this is MBF5's axis mirror). Continuity: donor cell through all six faces. Inner
  sphere: MBF5's reflecting core (own charge, MS and SS), or "pass" (swept charge removed, MBF5 DEPARTURES 6) for the
  single-stream runs with the stream, as MBF5's graded SS runs.
- **Host stream (effect i).** In the co-rotating frame the host's standing charge moves at
  v_s(x, t) = U0 + A t - Omega z x x, with U0 = -w y-hat, A = 0 on the circle (C2: -Omega z x (R0 x-hat + x)); for the
  rotation-off control C-C1 (SS), U0 = W x-hat and A = g_ext x-hat (MBF5's plunge stream along the push, sign +1).
  Density rho_G (MBF5's numbers, the law's phantom density of the record's Milky Way baryon model, PAL1 convention).
  Inflow through the outer sphere where v_s points in; uniform part removed from the sources (MBF5).
- **Readings.** MS: the body's own charge and the host stream as two streams, each single-valued, coupled through the
  one hold equation and Poisson (MBF5). SS: one clock, one velocity field for all charge, continued past a fold by
  MBF5's upwinded (Hamilton-Jacobi viscosity) scheme. The sticky bracket is not run (optional).
- **Starts.** S-EFE (graded): the static EFE held charge with the host field along -x, at rest in the body's
  non-rotating frame, i.e. v = -Omega z x x in the co-rotating frame (at the physical rate this differs from rest in
  the co-rotating frame only by Omega r; with it, C-C2 is a sharp test of the C and K terms: with P off, a static body
  seen from a rotating frame). SS with the stream starts from
  v = -w grad(y S(r)) - Omega z x x, S = r^2 / (r^2 + r_eq^2), r_eq as MBF5 (DEPARTURES 6, 12); this is irrotational
  in the host frame and equals v_s far away. S-ISO is not run (optional).
- **Effect (ii), "stream off".** On the circle the host's charge always streams past at w; "stream off" removes the
  host charge from the box (rho_G = 0, no inflow). With no host stream the MS and SS readings are the same single
  computation in this solver (one single-valued stream of the body's own charge, MBF5's scheme); it is run once and
  reported for both readings, stated as such. The SS word also rests on the SS runs with the stream (both effects).
- **Observables (C5).** At each graded radius: f_EFE = direction-averaged (g - g_N)/(g_static,EFE - g_N) =
  Q(<r)/Q_EFE(<r) by Gauss's law (area-weighted average over theta and varphi of d phi/dr minus the host's uniform
  part), with g_static,EFE from the static solve on the same grid; f_iso against the isolated law; settled:
  abs(delta f_EFE) <= 0.02 over the last plunge t_f of the run, or f_EFE < 0.05; t_f = first time f_EFE < 0.5 at the
  graded radius; r_s = smallest radius beyond which f_EFE < 0.5 (fine radial sample out to 5 times the largest graded
  radius, as MBF5); f_circular - f_plunge against this lane's own rotation-off run on the same grid (C-C1) and against
  MBF5's stored run. Also printed: along x, y, z (front, side, pole) values and the own charge left in the box.
- **Plunge t_f** (for run lengths, the settled window and the boost periods): the first time MBF5's stored MS effect
  (ii) series (`../MBF5_hosted_numerics/runs/`) has f_EFE < 0.5 at the graded radius (C5's definition), read by
  `mbf7_systems.py` (the wide binary at 10 kAU and Pal 4 at r_h set the boost periods).

## 3. Runs (each single-threaded, nice -n 10, OMP/BLAS threads 1, at most 4 at once, <= 4 GB, wall cap 90 min)

Systems and inputs (C3): wide binary (1.5 Msun; 5, 10, 20 kAU; R_GC 8.2 kpc; g_ext 1.778e-10 on both footings),
Pal 4 (r_h, 2 r_h; 104.1 kpc), Pal 3 (r_h, 2 r_h; 98.2 kpc), Draco (r_h; 82 kpc); x_e and rho_G from MBF5's
`mbf5_systems.json` (read only). Footings separate.

Run lengths: until the charge is gone (f_EFE < 0.05 at every graded radius and settled; automatic stop) or at least
5 plunge t_f, and at least MBF5's plunge length (30 t_M for the wide binary, 60 t_M for the Plummer bodies) where the
budget allows. Single-stream runs with the stream: the CFL step is set by the stream (w ~ 570 v_M for the wide binary)
crossing the smallest cells; the wide-binary stream runs are planned at 3 t_M (MBF5 ran its plunge's at 1.5 t_M); if
that is short of 5 plunge t_f, it is stated as a departure with the settled test over what was run.

1. **Controls.**
   - C-C3 (held at rest: Omega = 0, P off, stream off, nphi = 8): wide binary and Pal 4, both footings. Line
     max abs(f_EFE - 1) <= 0.05 (REPRODUCES-STATIC). Mutation twin (env MBF7_MUTATE=1: the +grad Xi force on the
     charge dropped) on the wide binary and Pal 4, canonical: must fail (max abs(f - 1) > 0.05, or the hold solve lost);
     outputs `*_MUTATE.*`.
   - C-C1 (rotation off, P on, C and K off): every system, both footings, MS (MBF5's effect (ii) set-up, host charge at
     rho_G accelerating with the push) against MBF5's effect (ii) MS; SS (MBF5's plunge stream along the push, pass core)
     against MBF5's both-effects sign +1 pass-core run, at MBF5's lengths. Run at nphi = 1 (MBF5's problem exactly) for
     all, and at nphi = 8 for the wide binary and Pal 4 (canonical, MS) to show the 3-D code keeps the axisymmetric
     solution. Line: f_EFE within 0.05 at the graded radii and the same per-system word; failure makes the circular word
     NOT EVALUABLE.
   - C-C2 (P off, C and K on, physical rate, nphi = 8): wide binary, Pal 4 and Draco, canonical, over the physical run's
     length. Line max abs(f_EFE - 1) <= 0.02.
   - C-C4 (mirror Omega -> -Omega): wide binary, canonical, MS, physical rate and boost N = 6. Line: same f to 1e-3.
2. **Physical runs** (nphi = 8, P, C, K on, T off): effect (ii) (stream off; MS = SS here) for every system and both
   footings; SS with both effects for every system and both footings; MS with the stream for the wide binary,
   canonical (checks the stream's share, at most 4e-4 in the plunge).
3. **Boost scan** (information only): Omega_b = 2 pi / (N t_f,plunge), N in {20, 6, 2}; push g_ext, R0_b = g_ext /
   Omega_b^2; C and K on, T off; wide binary at 10 kAU and Pal 4 at r_h, canonical; MS (= SS with the stream off in this
   solver, stated). Each at least 3 P_b or until the charge is gone; the wide binary's rigid core keeps f above 0.05,
   so its N = 20 run (3 P_b about 60 plunge t_f) runs to the budget's limit, stated. Any charge kept is reported with
   Omega_b / omega(r), omega(r) = sqrt(g(r) / r). N = 20 with T on: not run (T not carried).
4. **Convergence** (C2): wide binary at 10 kAU and Pal 4 at r_h, canonical, MS, physical rate: angular (nphi = 16,
   xlo) and radial-polar ("lo": dln r = 0.08, 32 theta cells, nphi = 8) against production; line abs(delta f) <= 0.03.
   One doubled-box run (r_out 4000 r_M) at the wide binary, canonical, MS.
5. **Core scan** (information): wide binary, canonical, MS, physical rate, r_in = 0.15 and 0.1 r_M (8 and 6 t_M, the
   lengths of MBF5's core scan).

Priority if the budget runs short: controls C-C3 and mutation, C-C1 (nphi = 1), physical effect (ii), physical SS,
boost scan, C-C2, C-C4, convergence, MS with the stream, core scan. Anything not run is listed in RESULT.md.

Compute budget: about 4-5 hours wall on a shared, loaded machine; at most 4 single-threaded processes at once.

## 4. Lean (C4)

`MBF7.lean` (Mathlib, the repo's pinned toolchain in `fable_independent_2026/lean_2026`):
1. circular orbit: g = Omega^2 R0, Omega != 0 implies g / Omega^2 = R0;
2. C1(a): s(theta)^2 = (1 - cos theta)^2 + (theta - sin theta)^2 has derivative 2 theta (1 - cos theta), which is
   >= 0 for theta >= 0 (HasDerivAt; if the derivative proof is not reached, the algebraic identity of the derivative
   expression and its sign are certified instead, and RESULT says exactly which);
3. C1(c, d): rational-input bounds on Omega t_f and sqrt(r / R0) from the printed inputs of `mbf7_systems.out`.
`MBF7_MUTATE.lean` (a wrong statement, e.g. derivative 2 theta (1 + cos theta) or g / Omega^2 = 2 R0) must fail to
compile. Axioms by #print axioms; no sorry. Compile output in `compile.txt` / `compile_MUTATE.txt`.

## 5. Words (C5, frozen there; applied as written)

Per system: CIRCULAR-STRIPPED (f_EFE < 0.5 at the graded radius), CIRCULAR-LAW-KEPT (f_EFE >= 0.9 at every graded
radius, settled, over >= 5 plunge t_f), CIRCULAR-PARTIAL otherwise (with the share, r_s, settled). Lane words per
reading and footing over the named systems: CIRCULAR-STRIPPED / CIRCULAR-LAW-KEPT / CIRCULAR-PARTIAL /
SPLIT-BY-READING / NOT EVALUABLE (with exactly what is missing). The wide binary's shares are upper bounds set by its
rigid core (MBF5 DEPARTURES 5).

## 6. Output

`mbf7_systems.py/.out/.json` (inputs: Omega, P, w, Omega t_f, sqrt(r / R0), boost periods), `mbf7_core.py`,
`mbf7_run.py`, `mbf7_batch.py`, `runs/*.json` (compact), `mbf7_aggregate.py/.out`, `F_TABLE.tsv`,
`MBF7.lean`, `MBF7_MUTATE.lean`, `compile*.txt`, `RESULT.md`, `DEPARTURES.md`. Logs are not committed.
