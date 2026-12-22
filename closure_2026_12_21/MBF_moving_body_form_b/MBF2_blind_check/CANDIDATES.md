# MBF2 (blind check): formulation, method and outcome meanings, written before any number

Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical
a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2) are run separately and never pooled. The cold component is the clock's
cold component (cold dark energy), not a particle. Read for this lane: FROZEN_CRITERIA sections 1, 3, 4, 7;
V3_FULL_PICTURE lines 1-110 and section 4.7; FORM_B_SIX_RULES lines 1-40. Nothing else from the moving-body record.

## 1. Formulation (derived from the weak-field system, V3_FULL_PICTURE lines 53-56)

Unknowns: the clock perturbation sigma, the potential phi, the clock charge density rho_tau, Xi.

- (E1) Xi = phi - d_t sigma + |grad sigma|^2/2.
- (E2) 4 pi G (rho_tau - rho_bar) = div[(1 - mu(|grad Xi|/a0)) grad Xi] - mu_K^2 Xi   (J_Y = mu - 1; rho_bar is the
  uniform cosmic cold background, removed from Poisson as usual).
- (E3) lap phi = 4 pi G (rho_b + rho_tau - rho_bar).
- (E4) d_t rho_tau + div(rho_tau v_tau) = 0 with v_tau = -grad sigma (form B rule 2: the clock equation is a conserved
  current; this is the equation that moves sigma).
- Then D v_tau/Dt = grad(Xi - phi) follows identically from (E1) (Bernoulli), as on line 56; baryons and test particles
  feel -grad phi.

Equivalent fluid reading used for the numerics: an irrotational fluid (rho_tau, sigma); at each instant Xi is the unique
solution of the convex constraint (E2) given rho_tau, phi solves (E3), and d_t sigma = |grad sigma|^2/2 - chi with
chi = Xi - phi. The dust is pushed by grad chi.

Static check (w = 0, sigma = 0): Xi = phi and (E2)+(E3) give div[mu grad phi] + mu_K^2 phi = 4 pi G rho_b, the line-47
law; rho_tau - rho_bar is then the held (phantom) density. Control C1: this to 1 per cent on each footing.

Dropped, with reason: the switched stiffness gamma_L (L* ~ 22 pc, far below the 1 kpc graded scale; it only adds
stiffness where D.P > 0); cosmic expansion (a non-expanding background over 10 Gyr; stated as a limitation).
rho_bar = 5.41 x Omega_b rho_crit (form B's X), the same number on both footings.

## 2. Method

1. Analytic: (a) Galilean covariance of (E1)-(E4) (sigma -> sigma + w.x - w^2 t/2 with chi invariant), so the boosted held
   state with the WHOLE clock co-moving is exact; the only thing that breaks it is the cosmic background rho_bar at
   rest. (b) Linear WKB around the held state: omega^2 = 4 pi G rho_tau (M - 1), giving an effective stiffness speed
   c_s(r). (c) A ram-pressure stand-off radius R_s(w, M) where rho_bar w^2 ~ rho_held c_s^2, and hence a candidate
   v_t(r, M). (d) Linear response of the unheld cosmic background (a dynamical-friction wake), which carries no law.
2. Numerical: body frame, axisymmetric (r, theta) log-radial finite-volume grid out to 3 Mpc; continuity donor-cell with
   face velocities -grad sigma; sigma by the Bernoulli equation with upwind |grad sigma|^2; at each step Poisson (linear,
   Dirichlet 0 at the outer edge) and the non-linear constraint (Newton, same edge). Inner edge r_in ~ r_M/3
   (r_M = sqrt(GM/a0)): a held core (body plus the static held charge inside r_in, assumed spherical and held, absorbing
   charge that falls in). Points inside r_in are reported as nan (they are all below the 10-per-cent extra-pull line).
   Upstream inflow of rho_bar at -w; downstream outflow. Two starts: (i) boosted_held: the static held charge at rest
   with the body, the background moving at -w (body frame); (ii) unheld: rho_tau = rho_bar everywhere, core = body only.
   Run to 10 Gyr; "steady" if every graded f moves by less than 0.02 between 5 and 10 Gyr.
3. f(r, w) = (g - g_N)/(g_static - g_N), g the inward radial pull on test particles, upstream (ahead of the body),
   downstream, across, and direction-averaged; g_static from the static solution on the same footing and mu_K.
4. Mutation (`*_MUTATE.*`): the dust force is set to -grad phi + 0.5 grad Xi (a wrong coupling); f must change.
5. mu_K = 1e9 per Mpc: checked analytically against the static law first.

## 3. What each outcome would mean

- f >= 0.9 at all graded points and speeds, steady: the held charge travels with the body; the at-rest background is
  too thin to strip it inside 100 kpc (LAW-SURVIVES-MOTION reading for this blind check).
- f < 0.5 beyond some (r, w): stripping by the background stream; v_t(r, M) then reported with its scaling, expected
  candidate v_t ~ [M^(3/2) (G a0)^(1/2) / (4 pi rho_bar r^3)]^(1/2) (a stand-off scale, not sqrt(2GM/r)).
- unheld start never reaching f ~ 1 within 10 Gyr: the held charge cannot be gathered from a uniform clock at cosmic
  density in that time in this non-expanding model (a statement about assembly, not about motion).
- no settling, a caustic or a solver failure (the hold flux saturates at a0): NO STEADY STATE / NOT EVALUABLE with the
  time and place.
