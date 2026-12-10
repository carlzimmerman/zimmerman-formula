# BHS1 addendum A2 — moving and time-dependent junctions (frozen criteria)

Committed ALONE, before any A2 script, Lean module or number. Carl's decision (2026-12-10): open addendum A2 to BHS1.
Information only: adopts nothing, changes no gate word, does not edit DRV1 files (a spine patch is written instead).
kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled. Cold dark energy is a gravitating field
component.

## 1. Questions

A1 found no static spherical solution of action (A) (weak field, point mass, mu_K = 0) with a falling clock near the
mass and a held clock (the law) farther out. A1 imposed continuity of r^2 P and Phi' at the interface. A2 asks:

- **Q1 (moving body).** A point mass moving at v through the cosmic clock frame (steady in the body frame, clock
  u -> -v far away). Is there a joined solution whose transition is set by v (KMS1's motion screen, KSD1's satellite
  clock)? Transition radius: GM/v^2, sqrt(GM/a0), something else, or none? First order in v, then beyond.
- **Q2 (cosmological clock).** Far clock = the expanding FRW clock (H != 0; weak-field static Schwarzschild-de Sitter
  for Lambda alone, adiabatic McVittie-type with the deceleration q for Lambda + matter). Does H / Lambda open a joined
  branch the static flat case lacks (matching near c/H or the zero-velocity / turnaround scale)?
- **Q0 (solution class, declared before computing).** The action (A) has no gradient term for the clock's velocity
  (c1 = c2 = c3 = 0, BHS1). So a stationary point may have a clock velocity u = grad psi that is continuous but has an
  unbounded gradient, and P may jump across a surface where u = 0. A2 reports every item in two classes:
  - **(W) weak:** finite action of (A), tau in C^1, P bounded, field equations hold in the distributional sense;
  - **(L) Lipschitz:** additionally u Lipschitz (bounded extrinsic curvature of the clock's leaves, so finite
    integral of K_ij^2 on bounded sets).

## 2. Method

- **3-D weak-field equations (sympy + by hand).** Body frame, tau = t - psi(x), u = grad psi, E = Phi + |u|^2/2,
  sigma = grad E, P = J'(|sigma|) sigma/|sigma|, rho_ph := div P. Expected (to check):
  - (M) div(grad Phi/K - P) = rho;
  - (C) div(rho_ph u) = 0, i.e. phantom density is a steady current carried by the clock.
  The spherical case must reduce to A1's (w Ecal = C).
- **Stream-tube statement (by hand, Lean core).** Flux rho_ph |u| A is constant along a stream tube; a potential flow
  has no closed streamlines (psi strictly increases along them); hence rho_ph = 0 on every streamline that reaches
  upstream infinity (where rho_ph = 0).
- **Q1, first order in v.**
  - (i) About the falling branch E = const: exact boosted solution |grad psi|^2 = v^2 + 2 GM/r (Coulomb eikonal in
    parabolic coordinates, closed form), Newtonian everywhere; caustic on the downstream axis; scale GM/v^2.
  - (ii) About the held AQUAL branch: drift equation div(rho_ph grad dpsi) = 0, l = 1 radial ODE on the exact
    point-mass AQUAL phantom profile; power-law tail rho_ph ~ r^-k gives exponents s(s + 1 - k) = 2. Question: can
    the uniform drift (s = 1) be imposed?
- **Q1/Q0 beyond first order.**
  - Class (W) static spherical shell family: Newton inside R, held AQUAL outside, a positive phantom shell at R where
    u = 0. Check (M), (C), D = E - Phi >= 0, the shell mass, and the log divergence of the integral of K^2 (grid
    refinement).
  - Spherical proxy for a flowing exterior: held halo to R2, jump up in P flux, free exterior with D -> v^2/2; scan
    the achievable E_inf.
- **Q2.** Spherical, weak field with the cosmic tidal term -q_c r^2/2 in Phi (q_c = Lambda c^2/3 for Lambda alone;
  q_c = H0^2 (Omega_L - Omega_m/2) today as an adiabatic diagnostic). Held relation H(sigma) = g_N - q_c r with
  H(s) = s|s|/(a0 + |s|). Junctions held -> free at r_j with P continuous (class L): integrate the free exterior
  (phantom mass m const), require D >= 0 out to 1e3 r_0 with D -> Hubble flow; record the window of r_j and the
  clock's Bernoulli constant E_inf(r_j). Units G = M = a0 = 1, scan the dimensionless h = sqrt(q_c) T_M over
  {1e-2, 3e-3, 1e-3, 1e-4, 6e-6}; h = 0 is the flat control.
- **Numbers.** GM/v^2 (v = CMB-frame speed: Sun / wide binary 370 km/s, Milky-Way-like galaxy and its satellites
  552 km/s), r_0 = (GM/q_c)^(1/3) (Lambda alone and today's q), r_M, against L* = 25 pc, MUT1's 0.06 pc and the
  solar-system screen (planetary ephemerides: law off to at least ~100 AU).
- Lean (library BHS1, new module `BHS1/Motion.lean`): closed forms only (drift exponents, Coulomb eikonal identity,
  Lambda zero-acceleration radius and sigma = 0 there, junction sign identity, no shell inside a held zone).

## 3. Controls

- **K0 (v -> 0 recovers A1):** the boosted falling branch -> E = 0 (Painleve-type, Newtonian); the drift problem is
  empty; h -> 0 (no Lambda): r_0 -> infinity and no class-(L) junction (A1's static result).
- **MUTATE:**
  - M-a: flip the sign of the cosmic tidal term (q_c -> -q_c, a decelerating background): the class-(L) Lambda
    junction must disappear (no r_0, every scan launch has D < 0 just outside r_j).
  - M-b: uniform phantom medium (k = 0) in the drift equation: the uniform drift s = 1 must then be allowed
    (positive control that the s = 1 exclusion is the tail's doing).
  - M-c: Lean twin `BHS1_A2_MUTATE.lean` with wrong statements must exit 1.

## 4. Words

Per question and class: **JOINED** (forced radius X, compared with L*, 0.06 pc and the solar-system screen) /
**JOINED WITH A FREE CONSTANT** (name the constant and the datum that fixes it) / **NO**. Per item DERIVED / PROVED
(Lean) / NUMERICAL / CITED / OPEN. If no case joins in any class: state that P14 / the held clock is an independent
postulate under (A) and write down (without adopting) the minimal extra term that would produce it. A2 may narrow A1's
verdict; it does not edit A1's files beyond appending departures.

## 5. By-hand guess (before any code)

- (C) is div(rho_ph u) = 0: phantom density rides on the clock. Stream tubes from upstream carry none, so in any steady
  moving-body solution the law can act only where the clock is held (u = 0) relative to the body.
- **Q1 first order:** held AQUAL halo: deep tail k = 2 gives s = 2 or -1, strong-field core k = 1 gives s = +-sqrt 2;
  s = 1 only for k = 0. A held halo cannot carry a uniform drift: the body drags its clock. Falling branch: exact,
  Newtonian, the only v-scale is the focusing caustic GM/v^2 (6.5 AU for the Sun at 370 km/s), where no law acts.
  Word in class (L): **NO** (v sets no transition radius).
- **Q0 / class (W):** a static spherical weak solution exists for EVERY R: falling core (clock released from rest at R,
  E = Phi(R)), Newton exactly inside R, a positive phantom shell at R carrying exactly the AQUAL halo's phantom mass
  inside R, the law exactly outside. That is P14's structure, jump included, with L* = R free. A1's continuity
  assumption excluded it. The integral of K^2 diverges logarithmically at R, so any clock-gradient term (K_ij^2) in
  the action removes the family. Word (W): **JOINED WITH A FREE CONSTANT** (R; datum: the core clock's Bernoulli
  constant E0 = Phi(R)). Moving body in (W): free constants as well.
- **Q2:** Lambda (q_c > 0) opens a class-(L) branch: held inside r_j, falling (Hubble-type) outside, with r_j in a
  window near r_0 = (GM/q_c)^(1/3), where the held clock's acceleration is 0 and the enclosed phantom mass returns to
  0. That is the law inside and the cosmic clock outside, the opposite orientation to P14. Guess the window's E_inf
  < 0 for all r_j, so the datum E_inf = 0 (the unperturbed comoving clock) excludes it. Word (L): **JOINED WITH A FREE
  CONSTANT** (r_j or E_inf), radius scale r_0: Sun ~ 120 pc, galaxy ~ 0.5 Mpc (not L*, not 0.06 pc). No branch before
  the onset of cosmic acceleration.
- Minimal extension (to be written down, not adopted): (A) has a single scale a0 (plus Lambda) and no clock-gradient
  term, so it cannot force a universal L*. A clock-expansion term lambda_K (div n)^2/(4K) would remove the class-(W)
  shells (dimensionless, so it carries no length); a universal L* needs an extra coupling with the dimension of a
  length.
