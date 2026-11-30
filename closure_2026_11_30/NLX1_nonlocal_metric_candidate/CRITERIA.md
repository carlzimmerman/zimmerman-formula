# NLX1 frozen criteria: a purely metric nonlocal candidate ("Exit B", proposed by Gemini's Neon)

Written by Claude (Opus) on a proposal from Gemini's Neon; not Neon's work. Frozen before any NLX1 script or NLX1
number exists. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Footings graded separately, never pooled: canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. Cold dark energy is a gravitating field component, never a particle.
No downloads. No sealed Gaia DR4 file is read or touched. Light compute: one process, nice 10, sympy + numpy/mpmath,
Lean 4 for the algebraic cores.

## 0. The candidate, as stated (signature -+++, x^0 = c t)

- R_m = R - 4 Lambda; psi = Box_ret^{-1} R_m (retarded, psi = psi_dot = 0 before any source); X_NL = g^{mn} d_m psi d_n psi.
- G_mn + Lambda g_mn = 8 pi G (T_mn + [T^NL_mn]^T) / c^4, [ ]^T Maggiore's transverse part
  (S_mn = S^T_mn + nabla_m S_n + nabla_n S_m, nabla^m S^T_mn = 0, decaying S_n).
- T^NL = rho_NL c^2 u_m u_n, rho_NL = (c^2 / (8 pi G)) D_a(nu(x) D^a psi), D the spatial derivative orthogonal to u,
  u the unit normal of tau_H with Box_ret tau_H = -1.
- x = sqrt(8 pi max(X_NL, 0) / Lambda); nu(x) = (1/2)(sqrt(1 + 4/x) - 1) exp(-(x/x_*)^p).
- Normalisation: canonical Lambda = 32 pi a0^2 / c^4 (kappa = 1/2). On alt the same x needs Lambda in x replaced by
  Lambda_alt = 32 pi a0_alt^2 / c^4 = 3 H0^2 / c^2: a normalisation choice, disclosed, as Neon says of the 8 pi.
- New constants (Neon's): x_*, p. The projector needs none (decaying boundary condition). tau_H needs none.

## 1. Background (graded) and the reported background

- **Graded background:** the record's QX15 main fit per footing (closure_2026_11_06/QX15_cmb_primary_likelihood/qx15.json,
  read-only): h, omega_b, omega_d; Omega_r h^2 = 4.18e-5 as in NEON04; flat, Omega_L = 1 - Omega_m - Omega_r.
  It is the background the candidate must reproduce if it is to keep the CMB.
- **Reported background B (not graded):** baryons + radiation + Lambda only, same h, flat (what the candidate has if
  rho_NL supplies no cold component on FRW).

## 2. Gates

### T0 (do first): the background part of psi in a galaxy today

- psi_bar(t) solves -(1/(c^2 a^3)) d/dt (a^3 psi_bar_dot) = R_m = 8 pi G rho_m / c^2 (radiation is traceless), so
  a^3 psi_bar_dot = -8 pi G rho_m0 t exactly under the retarded condition. Computed by direct ODE integration of
  Box psi = R_m on the background AND by the closed form; today psi_bar_dot(t0) = -3 H0^2 Omega_m t0.
- In a galaxy at rest in the cosmic frame, X_NL = 4 g^2 / c^4 - psi_bar_dot^2 / c^2 (static local part plus the
  homogeneous part; cross terms vanish). Sign change at g_* = c |psi_bar_dot(t0)| / 2.
- Readouts per footing: H0 t0, psi_bar_dot(t0)/H0, g_*/a0, the lead's c H0 / (2 a0); the sign-change radius for point
  masses log M_b 9.4 / 10.45 / 11.5 (and 10.8 for a Milky-Way-like mass) both on the law (g_law(r) = g_*) and on Newton
  (g_N = g_*); the ratio x / (g / a0) = sqrt(1 - (g_*/g)^2) at g = 10, 3, 1, 0.1 a0.
- **Line.** The law's regime is g/a0 in [0.01, 10] (the SPARC RAR range). BACKGROUND KILLS THE LAW if, under the
  stated equation, x differs from g/a0 by more than 0.01 dex anywhere in that range (that includes x = 0, where nu is
  infinite). BACKGROUND HARMLESS if it does not, or if the stated retarded condition or the stated u removes
  psi_bar_dot from X_NL (the removal must follow from the equation as stated, not be added). NOT EVALUABLE if psi_bar
  cannot be computed.
- Escape checks (graded as part of T0, argued and checked symbolically): (i) X_NL uses g^{mn}, so no choice of u enters
  it; (ii) the homogeneous solutions of Box psi = 0 on FRW are A + B int dt / a^3; retarded sets B = 0; any B that
  cancels psi_bar_dot today is a final-time condition, not retarded; (iii) the galaxy's own retarded psi adds a static
  part only at the order kept.
- **Reported reading R_h (not the candidate; defined now, not POST HOC):** X_h = h^{mn} d_m psi d_n psi with h from
  tau_H's normal. It drops the background part by construction. T1-T4 are also reported under R_h.

### T1: Neon's static-limit claims

- Claims: (a) psi -> 2 Phi_N / c^2; (b) X_NL -> 4 g_N^2 / c^4; (c) x = g_N / a0; (d) the law g^2/(a0 + g) = g_N from nu.
- Graded by linearising the stated equation (static, weak, psi_bar_dot set to 0 as Neon does): R_lin =
  (2/c^2)(2 lap Psi - lap Phi); its trace including [T^NL]^T. VERIFIED iff all four hold in the stated equation;
  FALSE (which) otherwise. If (a) fails, the law the stated equation does give is solved and reported (spherical), and
  the nu that would restore the law is reported (not adopted).
- Known answer KA1: the identity (1 + nu(y)) y = y_L with y_L^2 / (1 + y_L) = y exactly (sympy; Lean).

### T2: Phi = Psi in a static spherical galaxy (Neon's W3)

- Linear order: is static rho_NL u u already conserved, so that [ ]^T is the identity and the spatial stress is 0?
- Next order: static observers accelerate (u.nabla u = grad Phi / c^2), so nabla^m(rho_NL c^2 u_m u_n) = rho_NL grad_n Phi.
  Solve for S_n (spherical, decaying), form the spatial stress of [T^NL]^T, its anisotropic part, the slip Phi - Psi
  and |M_lens/M_dyn - 1| at 30 / 100 / 310 kpc for the law's halo of a point mass log M_b 10.45 and 11.5.
- **Line:** |M_lens/M_dyn - 1| <= 6.5e-5 at 310 kpc (v3s's own figure, rebuild_2026_10_22/V3W_v3s_weak_spots/README.md
  W3). PASSES / FAILS / NOT EVALUABLE. Reported for scale beside it: KiDS isolated A = 1.129 +- 0.206 / 1.035 +- 0.187
  (same file).
- Known answer KA2: for an isothermal halo (rho = v^2/(4 pi G r^2)) the hydrostatic pressure P = v^4/(8 pi G r^2)
  from the numerical integral to 1e-8 relative; the slip ratio v^2/c^2 in closed form.

### T3: still wells at z = 1100 (Neon's W1), report-level

- Linear scalar perturbations on the graded background at z = 1100, k = 0.01, 0.05, 0.1, 0.2 per Mpc (comoving), a
  tight-coupled baryon-photon fluid with no cold component other than rho_NL, potential amplitude from the record's
  A_s (QX15). Readouts: the sign of X_NL under the stated equation; under R_h, x, nu and rho_NL / rho_b, and whether
  rho_NL is an instantaneous functional of the potential (then it oscillates with the fluid).
- **Line:** PASSES iff rho_NL holds still (does not oscillate with the baryon-photon fluid) with rho_NL / rho_b within
  a factor 2 of 5.41. FAILS if it vanishes, oscillates with the baryons, or is undefined. NOT EVALUABLE if the linear
  equations cannot be closed.

### T4: Solar System and wide binaries

- Planets (AC15 / MS3 G1 lines as quoted in LSB1's criteria): anomalous acceleration at Earth 1 AU, Mars 1.524 AU,
  Saturn 9.58 AU below 8.7e-15 / 1.4e-15 / 7.0e-15 m/s^2. Cassini (AC15 / MS3 G3): Q_eff below 5.2e-27 s^-2,
  bounded conservatively by a_anom / r at 9.58 AU (stated bound, the l = 2 part is at most this).
- Anomalous acceleration in the static limit: a_anom = nu(x) g_N (Gauss, spherical Sun).
- Galaxy requirement on the cutoff: |log10[(1 + nu_cut(y)) / (1 + nu(y))]| <= 0.01 dex for all y in [0.01, 1e3].
- For p = 1, 2, 4: the window of x_* (lower end from galaxies, upper end from the tightest planet / Cassini line).
  **PASSES** iff the window is non-empty for at least one p on each footing, under the static limit; also reported
  under the stated equation (x reduced by g_*). FAILS otherwise.
- Wide binaries (reported prediction, not a gate): under the stated equation, the radius around a solar-mass star
  beyond which |g_sun + g_gal| < g_* (x = 0); under the static limit / R_h, the boost of the relative acceleration at
  s = 3, 10, 30 kau with the Milky Way's field at the Sun taken as (233 km/s)^2 / (8.2 kpc) in the 1-D aligned and
  anti-aligned QUMOND estimate (stated round reporting values). Compared in words only with the record's v3s statement
  that the stiffness screens wide binaries (neon_push/01_THEORY.md 1.3). No sealed file is read.

### T5: localising Box_ret^{-1} (Neon's W2), report-level

- Graded on the minimal localising action L = xi (Box psi - R_m) (and the same for tau_H): the kinetic matrix of
  (psi, xi). PASSES iff it has no negative eigenvalue; FAILS (ghost) if it has one. Reported beside it: whether the
  stated field equations follow from any action (the transverse projector is put in by hand, as in Maggiore's RT
  model), and that with retarded conditions the nonlocal form carries no free data for the extra mode.

## 3. Lane word

- DEAD AT T0 if T0 = BACKGROUND KILLS THE LAW on either footing.
- Else SURVIVES T0-T2 (CANDIDATE) if T0 HARMLESS, T1 VERIFIED, T2 PASSES on both footings.
- Else FAILS AT (gates). NOT EVALUABLE if T0 is NOT EVALUABLE.

## 4. Wrong twins (each must bite; MUTATE outputs written separately)

- MT0: drop psi_bar_dot from X_NL. The T0 grader must print BACKGROUND HARMLESS (shows it sees psi_bar_dot).
- MT1: replace nu by 1 + nu. KA1 must fail.
- MT2: drop the rho_NL grad Phi force (S_n = 0 at all orders). The slip must come out exactly 0, differing from the main
  run.
- MT3: plant rho_NL = 5.41 rho_b held fixed (not tied to the potential). The T3 grader must print PASSES.
- MT4: no cutoff (x_* = infinity). The planet lines must FAIL.
- Lean: NLX1.lean (cores: the law identity; EdS psi_dot = -2H; the sign change of X; the self-consistent law's zero;
  the restoring nu; the isothermal slip; the ghost determinant) exits 0; NLX1_MUTATE.lean with wrong copies exits 1.

## 5. Priors and what I had seen

- Seen: this brief (with the lead's rough c H0 / (2 a0) = 3.50 / 2.89), neon_push/START_HERE.md and 01_THEORY.md, FA3's
  RESULT.md and criteria head, QX15's background numbers, LSB1's Solar System lines, AC9 / V3W's W3 line, SSG1's Lean
  layout. No NLX1 number.
- Expected before any script (written now): T0 KILLS (g_* about 3 a0 on the graded background; the stated x = 0 makes
  nu infinite, it does not switch the law off); T1 FALSE at (a): R includes the trace of [T^NL]^T, so psi tracks the total
  potential and the stated nu gives a different law; T2 PASSES at order v^2/c^2; T3 FAILS; T4 a window exists; T5 a ghost.
- FA3 closed causal-memory kernels acting on the law's phantom along the khronon flow (I1), a0 memory (I3) and a
  history charge (I4). NLX1 adds: a purely metric nonlocal source (no khronon) whose memory is of R, not of the
  phantom, and asks first whether its cosmological memory leaks into galaxies.
