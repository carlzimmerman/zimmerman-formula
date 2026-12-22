# MBF6 hosted blind: candidates, method and outputs (written before any number)

2026-12-22. An independent blind check. Inputs read: `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 1-70 and
`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` lines 1-40, plus the inputs of the brief. No
other lane of the moving-body record was opened. Information only; moves no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, never pooled. The charge is cold dark energy, a
gravitating field component, never a particle.

## 1. The system to be derived (plan)

From V3 lines 53-56 with v = -grad sigma:

- Xi = phi - d_t sigma + |grad sigma|^2/2. Taking the gradient with v = -grad sigma (irrotational) gives
  grad Xi = grad phi + Dv/Dt, so Dv/Dt = -grad phi + grad Xi is an identity of the clock; equivalently, with S = -sigma,
  d_t S + |grad S|^2/2 + V = 0, V := phi - Xi (a Hamilton-Jacobi equation in the potential V).
- Hold: div[(1 - mu(|grad Xi|/a0)) grad Xi] = 4 pi G rho_tau - mu_K^2 Xi... (sign as on V3 line 54:
  4 pi G rho_tau = -[div(J_Y grad Xi) + mu_K^2 Xi], J_Y = mu - 1). At mu_K = 0 this inverts to Xi from rho_tau alone.
  The flux (1 - mu) grad Xi has magnitude a0 x/(1 + x) < a0 (x = |grad Xi|/a0): the inversion exists only while the
  enclosed charge stays below that flux bound; this will be checked in every solve.
- Poisson: lap phi = 4 pi G (rho_b + rho_tau). Continuity: d_t rho_tau + div(rho_tau v) = 0.
- Held state: v = 0 needs grad V = 0, Xi = phi + const, and the two equations add to div(mu grad phi) = 4 pi G rho_b:
  the line-47 law, with rho_tau = its phantom density. To be shown: the static EFE solution is an exact steady state of
  the time-dependent system when the body is held at rest relative to the host charge (control H-C2).
- A host: its held state has grad Xi_host = grad phi_host = -g_ext (uniform at the body), its charge rho_G at rest in
  the host frame. In a frame falling with the body, phi' = phi - phi_ext and Xi changes only by a function of time
  (to be shown), so every charge element is pushed by -A relative to the body (A = the body's acceleration), while the
  baryons are not. Total-force bookkeeping (self-forces of phi and Xi vanish) will be derived: the body's charge can
  follow the body only if the baryons' Newtonian pull on it equals Q A.
- Linear response about a uniform held background (density rho_0, field x_e): each Fourier mode of the charge obeys
  d_t^2 drho + Omega_k^2 drho = 4 pi G rho_0 rho_b,k with Omega_k^2 = 4 pi G rho_0 (M_k - 1),
  M_k = k^2 / (k.K.k), K = (1 - mu_e) I - mu_e L_e e e; to be checked against V3 line 61. Used for the stream's
  response time and for the time step of the solver.
- mu_K = 0.1 per Mpc: the term mu_K^2 Xi will be bounded against div(J_Y grad Xi) on the body scale analytically; a
  separate run only if the bound is not tiny.

## 2. Readings (side by side, never merged)

- MS: streams pass through each other. All charge moves in the one shared field V = phi - Xi; Xi is solved from the
  total charge; each stream is its own Hamilton-Jacobi branch. Charge elements keep their signed charge.
- SS: one single-valued clock. Past a fold the clock is the vanishing-viscosity solution of
  d_t S + |grad S|^2/2 + V = eps lap S, eps -> 0+ (Hopf-Lax / Burgers entropy solution, mass-blind shock speed).
  Charge is carried by grad S and accumulates on shocks. Bracket: momentum-conserving sticky charge (mass-weighted
  shock speed; the host stream's momentum flux rho_G w^2 deposited into the body's charge).

## 3. Method

- Static solves (both footings): the line-47 law with a uniform external field, axisymmetric, on a log-r by theta grid,
  finite volume, Newton iteration; rho_ph from the same discrete hold operator (so the discrete held state is exact);
  enclosed phantom charge Q_EFE(<r). Isolated reference: spherical, analytic, Q_iso(<r) = r^2 (g - g_N)/G.
- Dynamics: an axisymmetric particle-mesh solver in the body frame. Charge = signed ring elements (leapfrog);
  each step: deposit, Newton solve of the hold equation for Xi (total field, external part in the outer boundary),
  Poisson for phi', force -grad(phi' - Xi) - A on charge. Body free fall: A = (M_b g_ext + pull of the mobile
  charge on the baryons)/(M_b + charge of the held core). A core inside r_fz (near zone, stiffness M - 1 >> 1) is
  held with the body (assumption, flagged); r_fz stated per run and varied once if time allows.
- SS on the particle mesh: cells where streams cross (velocity spread above a set threshold) get one velocity:
  (v_min + v_max)/2 per component (HJ, mass-blind) or the |q|-weighted mean (momentum-sticky bracket). SS with the
  host stream: Hopf-Lax analytically (sweep time of the body's clock by the host's) plus a 1D Godunov check; the
  momentum-sticky bracket adds the ram acceleration rho_G w^2 / Sigma_col(R) on each column.
- MS with the host stream: the stream's density enters the hold source as a uniform term already in the host held
  state; its focusing wake and its share of Xi are bounded analytically (rho_G / rho_tau and G M / (r w^2)).
- Milky Way model for rho_G (stated in the script): Miyamoto-Nagai stellar and gas discs plus a Hernquist bulge;
  rho_G = (1/4 pi G) div[(nu(|g_N|/a0) - 1) g_N] (the law's phantom density, QUMOND form) at R = 8.2 kpc, z = 0, and at
  Galactocentric r = 104 kpc; both footings.

## 4. Cases and outputs

Per footing (canonical, alt) and reading (MS, SS; SS bracket where run), starting from the static EFE-held charge
and, where run, from the isolated held charge:

1. H-C2: body held at rest relative to the host charge, no stream: max |f_EFE - 1| at the graded radii.
2. H-C2b: body falling freely from rest relative to the host charge: surviving f_EFE, f_iso, time.
3. Wide binary: 1.5 Msun point mass; graded r = 10 kAU (also 2, 5, 20 kAU); g_ext = 1.778e-10 m/s^2;
   w_rel = 229.8 km/s; g_ext parallel to w (axisymmetric); the perpendicular case stated (what it would need).
4. Pal 4: M_b = 1.53e4 Msun (Plummer, half-mass radius r_h = 15.9 pc), graded at r_h; R_GC = 104 kpc; w = 152 km/s;
   g_ext = 0.092 a0 (canonical) / 0.084 a0 (alt).

Definitions: f_EFE(r) = Q_body(<r) / Q_EFE(<r) and f_iso(r) = Q_body(<r) / Q_iso(<r), with Q_body the charge within a
sphere of radius r about the body minus the host background; by Gauss's law on Poisson this is the angle-averaged
radial pull over Newton, (g - g_N)_avg = G Q(<r)/r^2. Also reported: r_s (f_EFE < 0.5 beyond it), the time to reach
the state (t_90 of the change), the body's fall rate A/g_ext, and whether the hold inversion's flux bound was hit.

Outputs: `mbf6_static.py` (`.out`, `.json`), `mbf6_dyn.py` (`.out`, `.json` per run), `mbf6_ss_hj.py` (1D check),
`mbf6_mw_rho.py`, a MUTATE twin `mbf6_dyn_MUTATE.py` (drops the grad Xi force on the charge; outputs named
`mbf6_mutate_*`, never a case variant of the main names; it must change the result), `RESULT.md`, `DEPARTURES.md`.
Compute: single-threaded, nice -n 10, OMP_NUM_THREADS=1, at most 3 processes, each under 4 GB and about 60 minutes.
