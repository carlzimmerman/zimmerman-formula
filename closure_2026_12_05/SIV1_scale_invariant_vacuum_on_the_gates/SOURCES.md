# SIV1 sources: what each paper says, as read (PROVISIONAL; paraphrased)

> Information only; a test of a published theory. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9
> stay ADOPTED. Adopts nothing.

Fetch numbers refer to `FETCH_LOG.md`. "Read twice" means two separate fetches gave the same transcription. Every
equation marked (sympy) is re-derived or checked in `siv1_derive.py`.

## S1. Maeder 2023, "MOND as a peculiar case of the SIV theory", arXiv 2302.06206, MNRAS 520, 1447 (fetches 1-4)

- Equation of motion (eq. 56): d^2r/dt^2 = -G_t M(t) r_hat / r^2 + kappa(t) dr/dt, with kappa = -lambda_dot/lambda
  (eq. 40) and lambda = t0/t in units with t0 = 1 (eq. 44). Read twice. (sympy: KA1, lambda constant gives Newton.)
- Time conversion (eqs. 52, 57, 58): t_in = Omega_m^(1/3); the fraction of age elapsed is the same on both clocks, so
  dt/dtau = (1 - Omega_m^(1/3))/tau0, a constant. Read twice.
- Present-epoch form (eqs. 63-64): d^2r/dtau^2 = -G M(tau0) r_hat / r^2 + (psi0/tau0) dr/dtau, psi0 = 1 - Omega_m^(1/3).
  Read twice.
- Mass (eq. 61): M(t) = (t/t0) M(t0): masses grow with SIV time. Read once here (fetch 3) and again in S2 (eq. 56 there).
- Size of the extra term (eq. 70): x = psi0 v r^2 / (tau0 G M). With the equilibrium v^2 = GM/r and M = (4 pi/3) rho r^3
  this is eq. 74, x = sqrt(2) psi0/xi (rho_c/rho)^(1/2), with xi = 2(1 - Omega_m^(1/3))/(1 - Omega_m) (eq. 72, from
  H0 = xi/tau0). Read twice. (sympy: eq. 70 -> eq. 74 is an identity; eq. 78 sqrt(2) psi0/xi = (1 - Omega_m)/sqrt(2).)
- Eq. 75 writes the same x with g_c/g_N, g_c = (4 pi/3) G rho_c r at the same r (fetch 4: r cancels, so eq. 75 is eq. 74).
  Eqs. 76-77: g = g_N [1 + x], deep limit g -> sqrt(2) psi0/xi sqrt(g_c g_N), said to hold where external masses cancel
  g_N. Eq. 80 then takes g_c at the Hubble-sphere radius r_H0: a0 = ((1 - Omega_m)^2/2)(4 pi/3) G rho_c r_H0 =
  ((1 - Omega_m)^2/4) n c H0, with n c = r_H0 H0, "n ~ 1" for Omega_m 0.2-0.3 (n = 2 for Einstein-de Sitter); eq. 81
  a0 = n c (1 - Omega_m)(1 - Omega_m^(1/3))/(2 tau0). Read twice. Fetch 4: the text gives no justification for
  evaluating g_c at r_H0 beyond stating it. (sympy: eq. 80 = eq. 81.)
- Section 4.2 (a second route, g = lambda g_N = sqrt(g'_N g_N)) leaves g'_N unspecified in the paper's own words.
- The paper gives no interpolation function; no Solar-System analysis. Its own numbers: a0 = 0.83e-8 cm/s^2 at
  Omega_m = 0.30, 1.09e-8 at 0.20.

## S2. Maeder and Gueorguiev 2023, "Action Principle for Scale Invariance and Applications (Part I)", arXiv 2310.16913, Symmetry 15, 1966 (fetches 17-18)

- Action (eq. 13): integral of (-lambda^2 R + 6 lambda^mu lambda_mu + c2 lambda^4) sqrt(-g). lambda is varied (eqs.
  23-26); the resulting second-order equation does not alone fix lambda = t0/t; a first-order gauging relation
  (homogeneous, isotropic, scale-invariant empty space) is still used (eqs. 27-29). The authors say no new field is
  introduced. Sign and propagation of the lambda kinetic term not analysed.
- Two-body secular results (eqs. 41-59): adot/a = psi/tau0, Mdot/M = psi/tau0, orbital speed constant
  (v^2 = GM/r_c), Tdot/T = psi/tau0, eccentricity constant; G kept constant. (sympy: the adiabatic solution, and a
  numerical orbit integration, reproduce adot/a = psi0/tau0 and vdot = 0.)
- Photons and null geodesics: not addressed. One quotation: the paper states that "no new field is introduced".

## S3. Gueorguiev 2024, arXiv 2409.11425, MNRAS Letters 535, L13 (fetches 9-10)

- a0(z) (eq. 16): a_M(z) = a_M0 (1+z)^(-3/2) [(1 - Omega_m)(1+z)^(-3/2) + Omega_m]^(-4/3), from a_M = kappa^2 c / H
  (eqs. 5-6, with the system radius set to r_H = c/H), the SIV scale factor a(t) = [(t^3 - Omega_m)/(1 - Omega_m)]^(2/3)
  (eq. 7), a_M(t) = c (t^3 - Omega_m)/(2 t^4) (eq. 8) and the constant dt/dtau (eqs. 9-10). Present value (eq. 17)
  a_M0 = c (1 - Omega_m^(1/3))(1 - Omega_m)/(2 tau0) = eq. 81 of S1 with n = 1. Read once in full (fetch 10); the
  formula is re-derived in sympy from eqs. 7, 8, 10 (that is the second reading).
- Omega_m 0.28 +- 0.04 from low-z data; 0.055 from both data sets, read by the author as little room for non-baryonic
  matter. Slope at z = 0 of log10 a0: (1 - 4 Omega_m)/ln(100), positive only for Omega_m < 0.25. Stated ratios at
  Omega_m 0.3: about 0.79 (z 1), 0.58 (z 2).

## S4. Maeder and Gueorguiev 2022, "Local Dynamical Effects of Scale Invariance: the Lunar Recession", arXiv 2204.13560 (conference, fetch 8; abstract only)

- SIV adds 0.92 cm/yr to the lunar recession; LLR 3.83 (+-0.009) cm/yr; the length-of-day record since antiquity
  (1.78 ms/cy) implies a tidal recession of 2.85 cm/yr; the 0.98 cm/yr difference is read as matching SIV.

## S5. Banik and Kroupa 2020, "Scale-invariant dynamics in the Solar System", arXiv 2007.00654, MNRAS Letters 497, L62 (fetches 6-7)

- Takes the expansion as rdot = r/t with t = 13.8 Gyr (28 mm/yr for the Moon), i.e. without the factor psi0 that the
  SIV papers' own eq. 64 carries (this lane uses the SIV papers' psi0/tau0, three times smaller).
- LLR: recession 38.05 +- 0.04 mm/yr, accounted for by tides to about 0.5 %; lunar angular acceleration
  Omega_dot = -25.80 +- 0.03 arcsec/cy^2; their eq. 4, Omega_dot/Omega = -(rdot_SID + 1.5 rdot_tide)/r, because SIV
  orbits keep v constant (Omega ~ 1/r) while tidal expansion keeps Kepler's law (Omega ~ r^(-3/2)). Their SID-compatible
  case gives -19.42 against -25.80, the stated "more than 200 sigma" (statistical error only).
- Also: G ~ t means Gdot/G ~ 7.2e-11 per yr (their reading); quoted bounds include asteroseismology
  (1.2 +- 2.6)e-12 per yr; stellar-age tension for old red giants.

## S6. Gueorguiev and Maeder 2024, review Part II, arXiv 2311.14569, Symmetry 16, 657 (fetches 12-16)

- lambda(t) fixed by the "SIV gauge" (empty space Ricci-flat, homogeneous, isotropic); the outlook lists deriving
  lambda = t0/t and the absence of spatial dependence as still open. Read twice (fetches 13, 15).
- Galaxy law (eq. 28): g = g_N + k^2/2 + (1/2) sqrt(4 g_N k^2 + k^4), i.e. g = (k/2 + sqrt(g_N + k^2/4))^2; g -> k^2
  (a constant) as g_N -> 0, not sqrt(a0 g_N). Eq. 31 treats x as (g_obs - g_bar)/g_bar. Read twice. (sympy: the
  square form.)
- Lunar (eqs. 36-40): dR/dtau = tidal (2.85 cm/yr from LOD) - 0.33 + psi0 R/tau0 (0.92 cm/yr) = 3.44 cm/yr against LLR
  3.83, about 10 % short. Read twice. Suppression: scale-invariant effects are said to be suppressed by matter and absent
  at or above the critical density, as a cosmological statement; no equation applies it to bound systems, and the lunar
  calculation applies the full term. Read twice.
- Growth: fluctuations grow faster than in Einstein-de Sitter at low Omega_m; no dark matter said to be needed. CMB: no
  SIV computation; proposed as future work. Lensing, gravitational waves, wide binaries, clusters: not addressed.
- BBN (section 3.7): fits need about one third to one fifth of the usual baryons and a non-zero non-baryonic content
  (Omega_m above Omega_b), not characterised; lithium high.

## S7. Maeder 2024, "Observational tests in scale invariance I: galaxy clusters and rotation of galaxies", arXiv 2403.08759 (fetch 20)

- Flat rotation curves attributed mainly to the secular expansion of orbits at constant speed over the galaxy's age
  (eqs. 50-55; r0/r1 ~ 1.57 for Omega_m = 0.045, tau1 = 6 Gyr), with the MOND-like a0 law (eqs. 56-57) a limited
  approximation over one or two rotations. Clusters: SIV virial masses below standard ones by 1.4-3.7 at Omega_m = 0.30
  (eq. 45, Table 1); numerical simulations called for. Steeper rotation curves predicted at high z. Uses
  Omega_m = Omega_b = 0.045 for the rotation analysis.
