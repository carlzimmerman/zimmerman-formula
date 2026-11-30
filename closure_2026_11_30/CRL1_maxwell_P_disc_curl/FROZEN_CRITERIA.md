# CRL1 FROZEN CRITERIA: does a Maxwell curl stiffness on the polarization change a thin disc's rotation curve? (2026-11-30)

Frozen before any script or number of this lane. Written by Claude (Opus) as a test lane on NEON07 part C (C6,
"transverse wrecks discs: premise VERIFIED, magnitude NOT VERIFIED"). Adopts nothing. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Not theory closed. Cold dark energy is a gravitating field component, never a particle. Nothing
here says the data favour the framework or LCDM. The construct tested carries a new constant, zeta_P (NEON07's); this
lane adds no constant to the record's action.

## Question

NEON07 part C tested a Maxwell kinetic term for the law's polarization, -(zeta_P/4) F^(P)_mn F^(P)mn with F^(P) = dP.
Off spherical symmetry the law's P has nonzero curl. NEON07 gives the curl stiffness relative to W as 1/(m_P L)^2,
9.4e8 at 10 kpc for m_P = (c 1 Gyr)^-1 (the propagation side) and 1.1e-3 for m_P = 2965 per Mpc (the escape side), and
did not size the change to a disc. CRL1 solves the static P equation with the curl term for an axisymmetric thin
exponential disc at log M_b = 9.4, 10.45, 11.5, at both ends of m_P, on both footings, and reports the change of v_c in
the plane at 1-30 kpc against the record's SPARC rms line for the action's exact field (QX8: 0.0560 canonical /
0.0558 alt dex).

## Physics (stated before any number)

Static, weak field, gamma_L = 0 (no screening term), mu_K = 0, units with K = 4 pi G. With Q = K P (an acceleration),
the static Lagrangian density (times K) of PAPER70 Eq. A plus the Maxwell term is

    -(1/2)|grad Phi|^2 - K rho_b Phi + Q.grad Phi - K W(|Q|) - (lambda^2/2)|curl Q|^2,   lambda^2 = zeta_P / K = 1/m_P^2,

with K W(|Q|) = a0^2 [-s - ln(1 - s)], s = |Q|/a0 (m_P^2 = K/zeta_P is NEON07 C3's gap in the normalisation
W ~ K|P|^2/2 near P = 0; the static magnetic part of -(1/4)F^2 is -(1/2)|curl P|^2). The field equations:

    lap Phi = K rho_b + div Q                                   (Phi)
    grad Phi = Q/(1 - s) + lambda^2 curl curl Q                 (Q)

- zeta_P = 0: Q = a0 grad Phi/(a0 + |grad Phi|), and div[mu(|grad Phi|/a0) grad Phi] = K rho_b, mu(x) = x/(1+x): the
  record's disc law (AQUAL form; QX4 aqual.py, graded on SPARC by QX8).
- With Y = grad Phi - lambda^2 curl curl Q, Q = a0 Y/(a0 + |Y|), and since div curl curl = 0, div[mu(|Y|/a0) Y] = K rho_b
  exactly at every zeta_P. The curl term moves the field from grad Phi to Y.
- zeta_P -> infinity: curl Q is forced to 0, Q = grad psi, Phi = Phi_N + psi, and psi obeys the AQUAL-like equation
  div[F(grad psi)] = K rho_b with F(q) = qhat a0 s^2/(1 - s), s = |q|/a0. This curl-free-P theory is a third form, neither
  AQUAL (the zeta_P = 0 law) nor QUMOND (lap Phi = div[nu grad Phi_N]); all three agree in spherical symmetry.
- Small zeta_P: a perturbation of first order in lambda^2/L^2 times the transverse part of Q.
- In axisymmetry with no azimuthal source, Q_phi = 0 (its equation is homogeneous with a positive operator).
- The two ends: lambda_prop = 1/m_P = c x 1 Gyr = 306.6 Mpc (m_P = 3.2616e-3 per Mpc) and lambda_esc = 1/(2965 per Mpc)
  = 0.3373 kpc (NEON07 KA-C2 and C5). m_P is a property of the construct and is the same on both footings.

## Inputs (paths, read-only)

- Solver scheme and the record's disc law: `closure_2026_11_06/QX4_udg/aqual.py` (finite volume on (ln r, theta),
  theta in [0, pi/2] with plane symmetry, faces clustered at the plane with p = 2, Dirichlet Phi = 0 at r_max, zero flux
  at r_min and on the axis and the plane; Picard with damping 0.7). Imported read-only for known answer KA2.
- SPARC line: `closure_2026_11_06/QX8_sparc_exact_field/README.md` line 20-21: exact field rms 0.0560 @ 0.58
  (canonical), 0.0558 @ 0.52 (alt).
- Disc setup, record-like: `closure_2026_11_10/EFN1_external_field_nonlinear/scs2_aqual.py` R_d_shen(M) (Shen et al.
  2003 late types, as quoted there from memory: PROVISIONAL as a literature relation, used only to set a record-like
  scale) and h_z = 0.196 R_d^0.633 (the same vertical scale QX8 uses for SPARC stellar discs). A purely stellar disc
  rho = M_b/(4 pi R_d^2 h_z) exp(-R/R_d) exp(-|z|/h_z), log M_b = 9.4, 10.45, 11.5 (the record's cells).
- m_P values: `neon_push/work/NEON07_three_class_closures/RESULT.md` section 4 (C5, C6, KA-C2).
- Units: kpc, km/s, Msun, G = 4.30091e-6 kpc (km/s)^2/Msun (aqual.py); a0 in (km/s)^2/kpc = a0_SI / (1e6/3.0857e19).
  Footings canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2.

## Method (frozen)

- Mimetic staggered discretisation on QX4's grid (r_min = 0.01 kpc, r_max = 1.0e4 kpc): Phi at cell centres, Q_r on
  r-faces, Q_theta on theta-faces, the curl omega = circulation / area at interior corners (dual cells), so that the
  discrete curl of a discrete gradient is 0 and a purely radial theta-independent Q has omega = 0 exactly. The
  discrete Lagrangian is the sum over faces, cells and corners of the density above with their volumes (2 pi r sin
  theta x area); the equations are its exact stationarity conditions, so the linear system is symmetric.
- Mixed form for the curl: B = lambda^2 omega at corners as an unknown, with the corner equation (C Q) - B/lambda^2 = 0.
  So 1/lambda^2 = 0 (the curl-free limit) is a well-posed system, and lambda = 0 drops the corner block.
- Picard: s frozen on each face during a linear solve (Q/(1 - s) is exactly W's gradient with s frozen); after each
  solve Y = Q/(1 - s_old) on faces, the other component interpolated as in QX4, s_new = |Y|/(a0 + |Y|), damped
  s <- s + 0.7 (s_new - s). Stop when max |s_new - s| < 1e-11 and the readout v^2 changes by less than 1e-11
  (relative); maxit 800. Sparse direct solve (SuperLU). Start: the previous solution of the same cell and footing.
- Readout: v_c^2 = dPhi/dln r on the plane-adjacent row (as aqual.midplane_vc), interpolated in ln r at 30 radii
  log-spaced from 1 to 30 kpc. delta log v (dex) = log10 v(lambda) - log10 v(0), same grid, same solver.
- Grids: graded rung (nr, nt) = (240, 72); check rung (360, 108).
- Ends: lambda_esc = 0.3373 kpc; lambda_prop = 3.066e5 kpc. Reported ladder (not graded): lambda_esc x 10, x 100.
- Compute: at most 2 processes, one thread each, nice 10; disk checked first.

## Readout and words (per end of m_P, per footing; never pooled)

Let D = max over the three cells and the 30 radii of |delta log v| on the graded rung.

- **DISC UNCHANGED**: D < 0.01 dex.
- **DISC CHANGED**: D >= 0.01 dex; the result states the cell, the radii and the size, and D against the SPARC line
  (0.0560 / 0.0558).
- **NOT EVALUABLE**: any graded solve not converged; or KA1-KA3 fail for that footing; or the check rung gives the other
  word (D on the two rungs on opposite sides of 0.01).

## Known answers (must pass)

- KA1 spherical: a Plummer sphere (log M = 10.45, b = 2 kpc), deposited exactly spherically (enclosed mass per shell
  times the cell's solid-angle fraction). At lambda_esc and lambda_prop, |delta log v| <= 1e-7 dex at 1-30 kpc (the
  curl term is exactly idle; the residue is the iteration tolerance), and the lambda = 0 solution matches the algebraic
  law nu(g_N/a0) g_N with the exact Plummer g_N to 0.005 dex at 1-30 kpc.
- KA2 zeta_P = 0 recovers the record's disc law: this solver at lambda = 0 against aqual.solve on the same Grid and the
  same cell masses (QX4's discretisation), |log v - log v_QX4| <= 0.005 dex at 1-30 kpc, every cell, both footings.
- KA3 huge-stiffness limit = the curl-free-P solution: the solve at lambda_prop against an independent solver of the
  curl-free theory (Q = discrete gradient of psi, Phi = Phi_N + psi, div[F(grad psi)] = K rho_b by Picard on the same
  grid), |difference in log v| <= 1e-4 dex at 1-30 kpc, every cell, both footings.

## Wrong twins (must bite)

- MT1 (zeta_P sign flipped, lambda^2 -> -lambda^2 at the escape end): the static energy -L must not be bounded below.
  Bite test: a trial transverse mode Q = curl(phi_hat b(r, theta)) with b a smooth bump of width 0.05 kpc centred at
  R = 5 kpc, z = 0.1 kpc in the 10.45 cell; its quadratic form sum_f V_f Q_f^2/(1 - s_f) + lambda^2 sum_k V_k omega_k^2
  (the second variation of -L along a transverse mode, at the converged lambda_esc solution) must be > 0 with the true
  sign and < 0 with the flipped sign. The twin's Picard result is also reported (converged or not, its D).
- MT2 (wrong limit, QUMOND read as the huge-stiffness end): the QUMOND disc (lap Phi = div[nu(|grad Phi_N|/a0)
  grad Phi_N] on the same grid) must fail KA3's 1e-4 dex tolerance against the lambda_prop solve in at least one cell
  on each footing. If it passes, KA3 has no teeth and KA3 is marked NO TEETH in the result.

## Lean 4

Algebraic cores in `CRL1.lean` (Legendre fixed point a0 s/(1 - s) = y for s = y/(a0 + y); the AQUAL flux
y - a0 y/(a0 + y) = y^2/(a0 + y); the curl-free flux a0 s^2/(1 - s) = y^2/(a0 + y); positivity of the second variation
for lambda^2 >= 0 and 0 <= s < 1; the div-free shift identity; lambda^2/L^2 = 1/(m_P L)^2 for lambda = 1/m_P; the
spherical circulation cancels) must compile (exit 0) in `fable_independent_2026/lean_2026`; `CRL1_MUTATE.lean`, with
every statement falsified, must fail (exit 1, an error in each).

## Priors (frozen)

- Escape end (lambda_esc = 0.337 kpc, comparable to h_z): DISC UNCHANGED 55 %, DISC CHANGED 40 %, NOT EVALUABLE 5 %
  (both footings alike). The curl of the law's P near a thin disc sits on the vertical scale h_z, so lambda^2/h_z^2 is
  of order 1 in the layer, but v_c responds to the potential, an integral.
- Propagation end (the curl-free limit): DISC CHANGED 60 %, UNCHANGED 35 %, NOT EVALUABLE 5 %. AQUAL and QUMOND differ by
  a few hundredths of a dex in thin discs; the curl-free-P form is a third member of that family.

## What I had seen before freezing

NEON07 RESULT.md (all), neon07.py part C (grep), neon_push START_HERE.md and 01_THEORY.md, QX4 aqual.py (all),
QX8 qx8.py (disc components) and README lines 1-40 (the 0.0560 / 0.0558 line, T up to -0.097 dex in low-surface-density
discs), EFN1 scs2_aqual.py lines 1-60 (R_d_shen, h_z), SSG1's run commands and Lean file headers. No number of this
lane. I derived the field equations, the Y identity and the curl-free limit above by hand before writing.
