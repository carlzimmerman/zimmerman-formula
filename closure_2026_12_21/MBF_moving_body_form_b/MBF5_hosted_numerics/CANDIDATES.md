# MBF5 hosted numerics: CANDIDATES (committed alone, before any script or number of this lane)

Lane MBF5 of the hosted addendum (`../FROZEN_CRITERIA_HOSTED_ADDENDUM.md`, H7). It follows H2-H5 of that file and,
where it is silent, `../FROZEN_CRITERIA.md`. Information only: it adopts nothing and moves no gate word. kappa = 1/2,
5.41 and L* are FITTED. Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are run separately and never pooled.
The clock's charge is cold dark energy, a gravitating field component, never a particle. Nothing here is a claim that
the data favour the framework.

## 1. Method

**Equations.** `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 47 and 53-56 (weak-field system), mu_K = 0 graded:

- hold: div[(1 - mu(|grad Xi|/a0)) grad Xi] - mu_K^2 Xi = 4 pi G (rho_tau - rho_uniform)
- Poisson: lap phi = 4 pi G (rho_b + rho_tau - rho_uniform)
- charge: d_t rho + div(rho v) = 0, d_t v + v.grad v = grad(Xi - phi) - a_body (body frame)
- static EFE held state (S-EFE): line 47 with grad psi -> g_ext far away; held charge = the discrete phantom of that
  solution on the same stencil, so the discrete held state has Xi - phi = const.

**Solver.** Copied from MBF3 (`../MBF3_nonlinear_time/mbf3_core.py`, `mbf3_run.py`), never edited there; the copy is
`mbf5_core.py` / `mbf5_run.py` in this folder and says so in its header. Body-frame, axisymmetric (r, theta)
finite-volume grid, log-spaced in r; non-linear hold solve (Newton with line search) and Poisson on the same
conservative 5-point stencil; pressureless charge streams advanced kick-then-drift with adaptive CFL; rigid held core
inside r_in (MBF3 DEPARTURES 2). Additions for the hosted problem:

1. **Scaled units.** G = M = a0 = 1: length r_M = sqrt(G M / a0), speed v_M = (G M a0)^(1/4), time r_M / v_M. The
   problem then depends on x_e = g_ext / a0, W = w_rel / v_M, rho_G r_M^3 / M, the body's profile (point mass, or
   Plummer with scale a / r_M) and r / r_M. Each named system and footing is mapped onto these numbers.
2. **Host field (effect common to all runs).** Uniform g_ext along the axis enters the hold and Poisson solves through
   the outer Dirichlet value g_ext z on both Xi and phi, so Xi_host - phi_host = const (X-D5 / T3).
3. **Host stream (effect i).** The host's held charge, density rho_G, uniform part removed from the sources (Jeans
   swindle, as MBF3 did for the cosmic charge), enters through the upstream half of the outer sphere at the
   instantaneous relative velocity -V_body(t).
4. **Host acceleration (effect ii).** The body's baryons accelerate at a_body = g_ext (graded set-up: the host's pull on
   the baryons, H2). In the body frame every charge stream then feels the pseudo-force -a_body; the host stream's
   inflow velocity is -(V0 + a_body t). Variant "self" (check, not graded): a_body = g_ext plus the Newtonian pull of
   the box charge on the body (momentum exchange with its own lagging charge).
5. **Geometry.** Axisymmetry forces g_ext parallel to w_rel: a radial plunge, run with both signs (in: a_body along
   the motion; out: against it). The circular-orbit (perpendicular) case is given as the bracket between the two
   signs; no 3-D run is planned.
6. **Readings, never merged.** MS: the body's own charge and the host stream as two interpenetrating streams, each
   single-valued, coupled only through the one hold equation and Poisson for the total charge. SS: one clock, one
   velocity field for all charge, continued past a fold by its Hamilton-Jacobi viscosity solution (MBF3's upwinded
   velocity, "held1"); sticky charge (MBF3 "held1m", density and momentum conserved) as a bracket only. SS start with a
   stream: v = grad(-W z S(r)), S = r^2/(r^2 + r_eq^2), r_eq where the direction-averaged |held charge| falls to rho_G
   (MBF3 DEPARTURES 6), with a variant at a smaller r_eq.
7. **Starts.** S-EFE (graded) and S-ISO (the isolated held charge, line 47 with g_ext = 0, placed in the field; Xi
   re-solved with the field's boundary value). If the hold equation has no solution for S-ISO (its flux is capped at
   a0), that is recorded as a result for that start.

**Observables (H5).** At each graded radius, per reading and footing, direction-averaged and along / against / across
the axis: f_EFE = (g - g_N)/(g_static,EFE - g_N) with g_static,EFE from the static solve on the same grid; f_iso =
(g - g_N)/(g_iso - g_N) with the isolated law; t_f (first time after which f stays within 0.02 of its final value);
r_s (smallest radius beyond which direction-averaged f_EFE < 0.5, from a fine radial sample). g is the radial pull on
test particles in the body frame, g = d phi/dr minus the uniform host part (as MBF3).

## 2. Named systems (H3), mapped to scaled numbers by the script `mbf5_systems.py`

- x_e: Sun and wide binary 1.778e-10 (graded) and 2.32e-10 m/s^2 (measured); clusters and dwarfs by the PAL1
  convention (Hernquist baryons 6.0e10 Msun, a_H = 3 kpc, law with the actual-field e_N 0.000160 / 0.000110,
  `closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py` lines 70-97, copied), checked against PAL1's printed Pal 4
  0.092 / 0.084 and Pal 14 0.141 / 0.128; the addendum's printed x_e used where it gives one (Pal 4, Pal 14, Segue 1).
- rho_G: the law's phantom density of the same baryon model at R_GC, rho_G = [1/(4 pi G R^2)] d/dR [R^2 (g_law - g_N)]
  (spherical; the formula and the numbers are printed per system and footing).
- Bodies: Sun 1 Msun and wide binary 1.5 Msun as point masses; clusters and dwarfs as Plummer spheres with scale
  a = r_h of H3 (PAL1's s = 1). Masses, r_h, R_GC, w_rel from H3.

## 3. Runs planned (each single-threaded, nice -n 10, OMP_NUM_THREADS=1, at most 6 at once, wall cap per run)

Grid lo: dln r = 0.08, 32 theta cells; hi: 0.053, 48. r_in = 0.3 r_M for point masses (where x > ~11, as MBF3), a small
fraction of a for Plummer bodies; r_out = 2000 r_M (box doubled: 4000).

1. Statics: S-EFE and S-ISO per system and footing; static f vs the analytic law; C1z (zero force in the discrete held
   state); mu_K = 0.1 per Mpc static solves (scaled mu_K r_M is 1e-9 to 1e-6, so a difference below 1e-6 is expected).
2. **H-C1** (host off: g_ext = 0, rho = cosmic charge): MBF3's 1e11 Msun canonical 230 km/s cases in scaled units
   (multi-stream held2, and single-stream held1 with r_eq = 300 kpc), compared with MBF3's stored runs at 10 / 30 / 100
   kpc; line f within 0.05. MUTATE twin.
3. **H-C2** (stream off, field on, body held at rest, host charge at rest): from S-EFE and S-ISO, MS and SS, for the
   Sun's x_e and Pal 4's x_e, both footings; REPRODUCES-STATIC if max |f_EFE - 1| <= 0.05 at the graded radii, else
   DIFFERS-FROM-STATIC with the amount, then checked by resolution and box. MUTATE twin.
4. **H-C2b = effect (ii) alone** (body falls from rest relative to the host charge): MS and SS, S-EFE and S-ISO, every
   system, both footings. Surviving share and time. MUTATE twin.
5. **Effect (i) alone** (stream at w_rel, body on a straight line, field in the hold equation): MS and SS, every system,
   both footings (the Sun's W ~ 700 only for short single-stream runs; the multi-stream Sun case at the record's W if
   affordable, else at a reduced W, stated).
6. **Both effects**, both signs, MS and SS (sticky as a bracket where it runs), every system, both footings; wide
   binary also at w_rel = 30 km/s (sensitivity). "self" acceleration variant on one or two cases.
7. **Convergence:** at least one case at lo and hi resolution and one with the box doubled.

Runs stop at a settled state or at a fixed time of tens to hundreds of r_M / v_M; the state at 10 Gyr is read from a
settled run (t_f is reported) rather than run in full, since 10 Gyr is 1e3 to 1e5 dynamical times of these bodies.

## 4. Output

`mbf5_systems.out/.json` (inputs), `runs/*.json` (small), `mbf5_controls.*` (+ `_MUTATE.*`), `F_TABLE.tsv` (per
system, reading, footing, effect, start: f_EFE and f_iso at graded radii, t_f, r_s, word), `RESULT.md` (per-reading,
per-footing words first, then tables: H-C1, H-C2, H-C2b, named systems, wide-binary gamma_pred against DR4
1.1375 +- 0.0475 / 1.1575 +- 0.0487 with the screen moved below 200 AU and with L* as adopted, the Solar System
answer at 1-200 AU against Park's Q2 line 5.2e-27 s^-2 and Cassini gamma - 1 <= 2.3e-5, cluster ordering flagged
POST HOC), `DEPARTURES.md` (numbered).

## 5. Departures already known

1. Tides are not included (uniform g_ext over the box); stated as missing.
2. Perpendicular (circular-orbit) case only as a bracket between the two parallel signs; no 3-D run.
3. The body's acceleration is fixed at g_ext (H2's wording); its back-reaction from the lagging charge only as a check.
4. Rigid held core inside r_in (MBF3 DEPARTURES 2): f there is an upper bound; the Solar System radii 1-200 AU lie
   inside it for the Sun, so H5b can only be answered by an estimate from the resolved radii, said as such.
5. 10 Gyr on the orbit is replaced by the settled state at the system's present x_e (and at pericentre as a bracket);
   no orbit integration.
6. Signed held charge (the EFE phantom can be negative in places) is carried as a signed density, as MBF3; the sticky
   bracket is ill-defined where the signs mix and is reported only where it runs.
7. H5d's class median over dwarfs, H5e and H5f are for MBF4 / the lead; this lane gives the per-system f and the
   implied sigma ratio sqrt(g / g_static) for Draco and Segue 1.
8. mu_K = 0.1 per Mpc only where a static solve converges and in a few dynamic checks; P9 NOT EVALUABLE.
