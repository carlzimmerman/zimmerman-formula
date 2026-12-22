# MBF2 (blind check): a point mass moving through form B's clock field

Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical
a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are run separately and never pooled. The cold component is the clock's cold
component (cold dark energy), not a particle. Written without reading MBF1, MBF3 or the earlier moving-body record.
This is a blind check for the lead to compare; the words below are this lane's reading under the frozen lines, not a
gate word.

## Answer in plain words

**The law does not survive motion in this solve. Once the at-rest clock reaches the held charge, the charge is
stripped from the body and the law's extra pull goes with it (LAW-LOST-ABOVE-v reading). Below a low speed it is lost
more slowly, and no steady state was reached at any speed above zero within 10 Gyr.** The same on both footings and at
mu_K = 0 and 0.1 per Mpc. mu_K = 1e9 per Mpc is NOT EVALUABLE: the static law itself is not the MOND law at kpc there.

- **Why.** The weak-field system is Galilean covariant (checked symbolically), so a body plus a held charge plus a clock
  all moving together is an exact steady solution. What breaks it is the clock at rest far away. The clock's flow is
  one irrotational flow, so its Bernoulli function is the same everywhere. A held region at rest with the body, inside a
  clock streaming past at w, needs a step of w^2/2 in chi = Xi - phi between the two. The held charge in the deep regime
  is too soft to carry that step. The stream pushes in, mostly along the upstream axis, at about twice w. When it
  reaches the inner region, everything outside the body's Newtonian core is swept off. What is left (f about 0.25 at
  3 kpc, 0.05 at 10 kpc, 0.015 at 30 kpc, under 0.01 at 100 kpc) is the charge inside r_M/3. The inner boundary
  holds that by assumption, so the true remainder is that much or less.
- **Speed scale (from the held-sphere runs, f < 0.5 at 10 Gyr).** v_t is about 33 km/s for 1e10 Msun (f >= 0.9 at 20,
  partial at 30, lost at 37 and 46) and about 65 km/s for 1e11 Msun (f >= 0.9 inside 30 kpc at 46, partial at 58, f < 0.6
  at 70, lost at 100, 150 and 230). The two footings agree to within a few per cent. v_t depends only weakly on radius
  over 10-100 kpc. It scales like M^0.3, close to the flat speed v_f = (G M a0)^(1/4) (ratio 1.78 for 10x the mass):
  **v_t ~ 0.3 v_f**. It is **not** sqrt(2GM/r): that gives 29 to 293 km/s across the graded points and a strong radius
  dependence, which the runs do not show. The ram-pressure stand-off estimate of CANDIDATES (R_s) does not describe the
  result either: the step is set by Bernoulli, not by rho_bar w^2.
- **Below v_t it is not steady.** At w = 10-58 km/s the stream's front still moves inward at 10 Gyr (for example
  1e11 at 46 km/s: 62, 41, 38, 35, 27 kpc at 2, 4, 6, 8, 10 Gyr), and near-threshold f is still falling. v_t at 10 Gyr is
  therefore an upper bound on the long-time threshold. These runs cannot say whether a non-zero threshold survives
  for much longer times.
- **How long it takes depends on where the at-rest clock starts.** In the boosted_held start (CANDIDATES (i)), the at-rest
  clock begins near the 2 Mpc edge, where the held density falls to rho_bar. The law is lost at about 1.8, 3.5-4.5 and
  4.5-6.5 Gyr for 600, 370 and 230 km/s. At 46 km/s it holds at 10 Gyr (f >= 0.95 everywhere, upstream/downstream
  0.95/1.04 at 100 kpc) only because the front has not yet arrived (at 0.63 Mpc at 10 Gyr). The tests give arrival times
  proportional to the starting distance, about R/(2w): 3.6, 6.5 and 9-10 Gyr for edges at 1.5, 3 and 6 Mpc at 230 km/s.
- **Unheld start (CANDIDATES (ii)).** A body with no held charge entering a clock at rest gathers almost none. At w = 0,
  after 10 Gyr, f = 0.11-0.13 at 3 kpc, 0.02-0.03 at 10 kpc and under 0.01 at 30-100 kpc, matching the analytic infall
  bound: the charge's own gravity is cancelled by the hold at linear order, so it falls only under the body's Newtonian
  pull. Moving bodies gather less (f about 0.01 or less; those runs stop at 1 Gyr by the early-stop rule, and w = 0
  bounds them). In this non-expanding model the law cannot form from a uniform clock at cosmic density within
  10 Gyr, moving or not. This is a statement about assembly, not about motion.
- **Solver stalls at 600 km/s.** In the 1e10 boosted_held runs (1.78 Gyr) and both held-sphere runs (0.22-0.24 Gyr), the
  hold constraint's Newton solve stalls at a residual of about 1e-8, right at the tolerance, at the moment the stream
  hits, even with dt cut by 64. These runs are marked failed, and their table rows carry the last good output (f
  about 1, at t = 1.5 and t = 0). This is a numerical stall at impact, not shown to be a singularity. The 1e11
  boosted_held runs at 600 km/s pass through and are lost, like every other run above v_t.

Per footing and mu_K, in the frozen words: canonical, mu_K = 0 and 0.1: LAW-LOST-ABOVE-v, v_t(10 Gyr) about 33 / 65 km/s
for 1e10 / 1e11, with NO STEADY STATE below v_t within 10 Gyr. alt, the same, v_t about 33 / 65 km/s. mu_K = 1e9:
NOT EVALUABLE. For the unheld start: no law at any speed (f <= 0.13 at 10 Gyr, w = 0).

## Derivation (summary; CANDIDATES section 1)

Fields: sigma (clock), phi, Xi, rho_tau (the clock's charge). Equations: Xi = phi - d_t sigma + |grad sigma|^2/2;
4 pi G (rho_tau - rho_bar) = div[(1 - mu(|grad Xi|/a0)) grad Xi] - mu_K^2 Xi; lap phi = 4 pi G (rho_b + rho_tau - rho_bar);
continuity of rho_tau with v_tau = -grad sigma (the clock equation as a conserved current). These give the charge a
force grad(Xi - phi), line 56, and the static law of line 47 when sigma = 0. For given rho_tau the hold constraint is
convex, so Xi is unique, but its flux (1 - mu)|grad Xi| is capped at a0. The linear WKB dispersion
omega^2 = 4 pi G rho (M - 1), with M - 1 between x and x(2 + x), reproduces V3_FULL_PICTURE line 60. Galilean
covariance: sigma' = sigma(x + w t) + w z + w^2 t/2 leaves chi unchanged (sympy, mbf2_analytic.out; the MUTATE twin
drops the w^2 t/2 and fails). Linear response of the unheld cosmic background: Xi - phi = 0 at mu = 0, mu_K = 0, so the
charge does not self-gravitate and the body only raises a dynamical-friction wake with no law in it.

Numerics (mbf2_solver.py): body frame, axisymmetric (r, theta), log-radial finite volume from r_in = r_M/3 to 2 Mpc
(76 by 24 cells). The charge is advected donor-cell with face velocities -grad sigma; sigma follows the Bernoulli
equation with a Godunov upwind Hamiltonian; at each step Poisson is solved directly and the hold constraint by Newton
with a line search. Inflow of rho_bar = 5.41 Omega_b rho_crit = 2.28e-27 kg/m^3 (both footings) arrives at -w from
upstream. The inner core (body plus its static held charge, spherical) absorbs inflow. Time steps are limited by CFL and
by the stiffness frequency. Three starts: boosted_held, unheld and held_sphere (DEPARTURES D3). Gamma_L
(L* ~ 22 pc) and cosmic expansion are left out.

## Tables

- `F_TABLE_BLIND.tsv` (moving unheld runs carry t = 1: they stopped early at f ~ 0.01, bounded by the w = 0 run): the graded grid (boosted_held and unheld; mu_K = 0 in full; mu_K = 0.1 on 230 and 46 km/s,
  canonical, and 230 km/s alt). Points inside the core are nan. In t_Gyr, "steady" means stripped and steady (early
  stop) or unchanged with no moving front. A number is the time of the last good output (10 = reached 10 Gyr).
- `F_TABLE_HELD_SPHERE.tsv`: the threshold runs (held sphere of 300 kpc), w = 0, 10, 20, 30, 37, 46, 58, 70, 100, 150, 230
  and 600 km/s.
- `RUN_STATUS_*.tsv`: per run, any failure, retries, front position, peak held flux / a0 and wall time.

Main numbers (f_avg; 10 Gyr unless stated):

| start | M | w km/s | 3 kpc | 10 kpc | 30 kpc | 100 kpc | note |
|---|---|---|---|---|---|---|---|
| boosted_held | 1e10 can | 0 | 1.000 | 1.000 | 1.000 | 1.000 | C1 |
| boosted_held | 1e10 can | 46 | 1.000 | 1.000 | 1.000 | 0.999 (up 0.95, down 1.04) | front not arrived |
| boosted_held | 1e10 can | 230 | 0.29 | 0.06 | 0.02 | 0.00 | lost by 5 Gyr |
| boosted_held | 1e11 can | 370 | core | 0.26 | 0.06 | 0.02 | lost by 4.5 Gyr |
| held_sphere | 1e10 can | 20 | 1.00 | 1.00 | 1.08 | 0.93 | front at 21 kpc, moving |
| held_sphere | 1e10 can | 30 | 1.02 | 0.79 | 0.56 | 0.44 | being stripped |
| held_sphere | 1e10 can | 37 | 0.30 | 0.06 | 0.04 | 0.17 | lost |
| held_sphere | 1e11 can | 46 | core | 1.00 | 1.03 | 0.90 | front at 27 kpc, moving |
| held_sphere | 1e11 can | 58 | core | 1.00 | 0.92 | 0.67 | being stripped |
| held_sphere | 1e11 can | 70 | core | 0.57 | 0.40 | 0.36 | being stripped |
| held_sphere | 1e11 can | 100 | core | 0.27 | 0.06 | 0.02 | lost (8.5 Gyr) |
| unheld | 1e10 can | 0 | 0.13 | 0.03 | 0.01 | 0.00 | assembly only |

Up and down split strongly after stripping. Downstream f can go negative, because the charge swept behind the body
pulls test particles away from it. Across stays near the average.

## Controls (mbf2_controls.out)

- C1: the static solution matches the law to 0.10-0.31 per cent on each footing (below the 1 per cent line). The w = 0
  runs hold |f - 1| < 5e-5 for 10 Gyr. With mu_K = 0.1 per Mpc the static pull at 3-100 kpc moves by under 0.2 per cent,
  and every mu_K = 0.1 run matches its mu_K = 0 twin to 0.01 in f_avg.
- C4 (Galilean): exact (symbolic). It locates the whole effect in the at-rest clock.
- Resolution (old tolerance; up to arrival): doubling Nr or doubling Nt changes f(100 kpc, 5 Gyr)
  by less than 0.01 and the arrival time by less than 1 per cent. Changing the outer radius moves the arrival time in
  proportion (D1, D3). Cutting rho_bar by 10 delays arrival from 6.5 to 7.3 Gyr.
- Mutation (`*_MUTATE.*`): with the charge's force set to -grad phi + 0.5 grad Xi, f moves at once even at w = 0
  (1.19, 1.89, 6.3 and 2.3 at 3-100 kpc by 3 Gyr). The mutation bites. The analytic MUTATE twin
  (mbf2_analytic_MUTATE.out) breaks the Galilean identity.

## Limits

The inner core (r < r_M/3) is held rigidly by assumption, so f there and its imprint just outside are not tested.
Axisymmetry rules out non-axisymmetric instabilities. The single-valued potential flow cannot follow multi-stream
crossings: donor-cell diffusion acts like adhesion at caustics. The background does not expand. 10 Gyr is short of the
long-time state below v_t. The mu_K = 0.1 subset is partial (compute cap).
