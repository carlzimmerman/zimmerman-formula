PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA11 criteria (frozen before any mechanism is evaluated): is there a dark medium whose response is a thermal occupation number?

Committed alone, before `pa11.py` exists. Record check: `RECORD_CHECK.md`. No network. POST HOC in the sense that the
target law is known; a match is a candidate, never an adoption. Inside Path A the component is the **dark medium**.
Any candidate must be non-baryonic and not a mirror copy of ordinary matter.

## 0. The target (fixed)

- nu(y) = 1 / (1 - exp(-sqrt y)) = 1 + n(x), x = sqrt(y), y = g_N / a0, n(x) = 1 / (e^x - 1).
- Footings (never pooled): canonical a0 = 9.360324825027975e-11, alt a0 = 1.1312035414413022e-10 m/s^2. Each footing's
  rho_Lambda is read back from a0 = (1/2) c sqrt(G rho_Lambda) (kappa = 1/2 FITTED). H0 = 67.4 km/s/Mpc for both
  (PA4's pinned inputs: canonical Omega = 0.6847, alt Omega = 1.0).
- Point mass M, r_M = sqrt(G M / a0), sigma_*^2 = sqrt(G M a0): x = r_M / r = |Phi_N| / sigma_*^2; M_d(<r) = M n(x);
  rho_d = M r_M n (n + 1) / (4 pi r^4); Phi - Phi_N = sigma_*^2 ln nu. The script re-checks these identities (sympy,
  mpmath at 40 digits) first; if any fails, the lane stops and reports it.
- Mutation twin: nu_mut(y) = 1 / (1 - exp(-y)) (sqrt(y) replaced by y).

## 1. Comparison metric (fixed)

- Grid: 2001 values of y log-spaced on [1e-3, 1e2].
- D = max over the grid of |log10 nu_mech(y) - log10 nu(y)|, in dex.
- Constants: each mechanism's constants are fixed by its own physics plus at most ONE overall scale matched to a0.
  Constants that the mechanism's physics does not fix are scanned on the grids of section 3 and the smallest D is
  reported (generous to the mechanism). A pass reached only through scanned constants carries the tag
  **FREE CONSTANTS**.
- Low-acceleration limit right iff, at y = 1e-3, |log10 nu_mech - log10 nu| < 0.01 AND the local slope
  d log nu_mech / d log y is within 0.05 of the target's slope there.
- The units in all dimensionless runs: G = M = a0 = 1, so r_M = 1, sigma_*^2 = 1, x = 1/r.

## 2. Words (fixed)

Per mechanism (and per row inside a mechanism):
- **REPRODUCES THE FORM**: D < 0.01 dex, the square root and the 1 / (1 - e^(-x)) both follow from the mechanism's
  stated physics (Lagrangian, equation of motion or equilibrium condition), constants fixed by that physics plus at
  most one scale, AND the same mechanism reads DOES NOT against the mutation twin.
- **REPRODUCES THE LOW-ACCELERATION LIMIT ONLY**: low-acceleration limit right (section 1) and D >= 0.01, or D < 0.01
  only with a tag below.
- **DOES NOT**: neither.

Tags, printed beside a row's D, which bar the word REPRODUCES THE FORM:
- **FREE CONSTANTS**: D < 0.01 needs a scanned constant not fixed by the stated physics.
- **POSTULATED RESPONSE**: the force on baryons is set equal to a chosen spectral weight or chosen function of an
  occupation number, rather than following from a stated coupling and the medium's equation of motion or equilibrium.
- **FORM INSERTED**: the 1 / (1 - e^(-x)) or the sqrt is written in by hand. Such a row is a restatement and reads
  DOES NOT for the lane word whatever its D (its D is printed for information).

A mechanism's word is the best word among its rows. A numerical match of constants (section 4, M4 table) is
**COINCIDENCE**, never a mechanism.

Lane word: **A MECHANISM REPRODUCES THE FORM** (named; then a CANDIDATE, not adopted; kappa stays FITTED unless the
mechanism fixes the 1/2, which must be shown) / **LOW-ACCELERATION LIMIT ONLY** (the best is that) / **NONE**.

## 3. Candidate list (fixed; nothing added after this commit)

**M1. Ideal Bose medium, attractive coupling (energy -|Phi| per unit mass), isothermal at sigma^2 = c sigma_*^2.**
Local density approximation: rho = rho_Q g_{3/2}(z_loc), ln z_loc = ln z + x/c - beta_sg Phi_d / c + beta_sg M_c / (c r),
with the normal density capped at rho_Q zeta(3/2) where z_loc >= 1 (the excess is condensate; an ideal condensate
has no pressure and its mass M_c >= 0 is placed at the centre). The boost is nu_mech = 1 + M_c + M_d,normal(<r) (units
of M). Rows:
- M1a test medium (beta_sg = 0, its own gravity counted for the baryons' force but not for its own equilibrium).
- M1b self-gravitating (beta_sg = 1, isothermal closure; Phi_d from its own enclosed mass, Phi_d(r_in) = 0).
- "Normal phase alone" = M_c = 0; "with a condensed phase (z = 1)" = ln z = 0 and M_c in {0.01, 0.1} (M_c = 0 also run).
- Scan: c in logspace(-1.5, 1, 21); ln z in linspace(-12, 0, 25); rho_Q in logspace(-6, 4, 21) (units M / r_M^3);
  M_c in {0, 0.01, 0.1}. Integration: RK4 on 3000 log steps of r in [1e-3, 40], vectorised; g_{3/2} tabulated with
  mpmath on ln z in [-40, 0] (g = z below -40).
- Plus the exact inverse test (Boltzmann limit, analytic, and the Bose LDA, numeric): is the target's rho_d an
  equilibrium rho proportional to g_{3/2}(exp(ln z - (s |Phi_N| + beta Phi_d) / sigma^2)) for any constants
  (s = -1 here, s = +1 in M2)? With Phi_d = sigma_*^2 ln nu. Word IS / IS NOT: IS iff the spread (max - min) over the
  grid of ln z implied by the target is < 1e-3 for some (rho_Q in logspace(-6, 4, 41), c in logspace(-1.5, 1, 41),
  beta in linspace(0, 4, 41)). Grid points where the target density exceeds the cap make that triple inadmissible.

**M2. The same medium with the sign for a hole (energy +|Phi_N| per unit mass from the baryons; its own
self-gravity attractive, beta_sg = 1 in M2b, 0 in M2a).** ln z_loc = ln z - x/c - beta_sg Phi_d / c. Same scans
(M_c = 0; z <= 1). The result states what physics could give the sign (a repulsive baryon coupling, a gradient or
pressure term, a polarisable dipolar medium in the manner of Blanchet's) and whether the density is the target's
n (n + 1) / r^4 or only its Boltzmann tail e^(-x). The inverse test is run with s = +1.

**M3. Two-fluid superfluid medium with a phonon-mediated force (BK type; PA1's form).**
- M3a pure phonon (superfluid fraction 1): nu = 1 + 1/x (PA1, a0 the one scale).
- M3b local superfluid fraction f_s from a stated model: the semi-ideal Bose medium (Thomas-Fermi condensate
  n_c = A ln z_loc where z_loc > 1, thermal cloud n_T = rho_Q zeta(3/2) there, condensate absent where z_loc <= 1),
  test medium in the point-mass potential, both signs s = -1 (attractive) and s = +1 (hole sign): ln z_loc = ln z - s x / c.
  f_s = q L / (q L + 1), L = max(0, ln z_loc), q = A / (rho_Q zeta(3/2)). Force: nu = 1 + f_s^(p/2) / x with p = 1
  (f_s enters a0 linearly) or p = 2 (f_s enters the phonon amplitude linearly). Scan c in logspace(-1.5, 1, 26), ln z in
  linspace(-12, 12, 49), q in logspace(-3, 3, 25), p in {1, 2}, s in {-1, +1}. The temperature tie sigma^2 = c
  sigma_*^2 (temperature set by the galaxy's mass, CFG44's "temperature-slaved fluid") is a cost, printed.
- The fraction the target needs, f_s^(p/2) = x n(x) = x / (e^x - 1), is printed beside.

**M4. Thermal (KMS) reading.** A medium mode at frequency omega in a thermal state at temperature T; x = hbar omega /
k T. Rows (each: one scale matched to a0):
- M4a static linear response of the mode (fluctuation-dissipation: the static susceptibility of a linear mode does not
  depend on T): nu = 1 + chi0, chi0 scanned in logspace(-3, 2, 101).
- M4b force proportional to the symmetrised fluctuation weight coth(x'/2), x' = k x, k matched (one scale): nu = coth(k x / 2).
  Tag POSTULATED RESPONSE.
- M4c force proportional to the emission (stimulated + spontaneous) weight 1 + n(x). Tag POSTULATED RESPONSE; with
  omega = sqrt(g_N / l) also tag FORM INSERTED unless a coupling giving it is written in this lane.
- M4d classical (Rayleigh-Jeans) bath, equipartition: nu = 1 + k T / hbar omega = 1 + 1/x.
- The square root needs omega = sqrt(g_N / l) at one length l (pendulum, or a gravity wave of wavenumber 1/l), so
  a0 = l (k T / hbar)^2. Table, per footing: l for T in {Gibbons-Hawking at H_Lambda = sqrt(8 pi G rho_Lambda / 3);
  Gibbons-Hawking at H0; Unruh at a0 (k T = hbar a0 / (2 pi c)); the rate sqrt(G rho_Lambda) in Gibbons-Hawking form
  (k T = hbar sqrt(G rho_Lambda) / (2 pi)); CMB 2.7255 K}, as ratios to {R_dS = c / H_Lambda, the Hubble radius
  c / H0, L = c / sqrt(G rho_Lambda), and 2 pi times each}. A ratio is **named** only within 1 % of 1, 2, 1/2, pi,
  2 pi, 1/(2 pi) or their squares (1, 4, 1/4, pi^2, 4 pi^2, 1/(4 pi^2)); a named ratio is flagged COINCIDENCE and is
  not a mechanism. The word needs a stated reason for omega = sqrt(g_N / l) with l universal.

**M5. A medium of quantum oscillators polarised by the baryon field** (nu = 1/2 + (1/2) coth(sqrt(y)/2)). The bound
mass of a dipolar medium is M_d(<r) = -4 pi r^2 P_r, so the target needs |P| = n(x) g_N / (4 pi G).
- M5a harmonic oscillators of fixed frequency, linear static response (T-independent, quantum = classical; checked in
  sympy over the thermal ensemble): nu = 1 + chi0, scanned as M4a.
- M5b pendulum-type oscillators (omega = sqrt(g_N / l)), mass dipole of a hanging oscillator m l (1 - <theta^2>/2),
  uniform number density n_p: M_d(<r) = 4 pi r^2 n_p |p|. One amplitude scanned in logspace(-4, 2, 121); the thermal
  part's coefficient scanned in logspace(-4, 2, 61).
- M5c the susceptibility the target needs, chi = chi0 n(hbar omega / k T) with hbar omega / k T = sqrt(g_N / a0):
  printed as the requirement (FORM INSERTED), with the frequency and bath it needs (same l table as M4).

## 4. Kill tests (fixed; graded only for a mechanism that reads REPRODUCES THE FORM; the target's own numbers are
printed for every run as information, since any mechanism that reproduces the form inherits them)

- (K-a) mass budget: medium mass inside 100 kpc of a 1e11 Msun point mass, M n(r_M / 100 kpc), against the cosmic
  share 5.41 x 1e11 Msun. Grade: FAILS if it exceeds the share by more than a factor 2 on a footing.
- (K-b) no double counting: does the medium's own Newtonian gravity add to the law's boost? Grade FAILS if the
  mechanism's medium has gravitating mass beyond the bound / enclosed mass that already is the boost (state the extra
  as a fraction of the boost at 100 kpc).
- (K-c) Solar System: extra acceleration at Saturn's orbit (9.5826 AU), g_N n(sqrt(g_N / a0)); FAILS if > 1e-14 m/s^2
  (a stated, conservative line).
- (K-d) rich cluster: nu at 1 Mpc for 1e14 Msun of baryons (number, no grade).
- (K-e) fugacity rule: what sets z in a faint gas-rich galaxy against a matched disc (statement); the z a faint-class
  row 0.65 dex below the law at y = 0.1 would need is printed.
- Constants: G = 6.67430e-11, Msun = 1.98847e30 kg, kpc = 3.0856775814913673e19 m, AU = 1.495978707e11 m,
  hbar = 1.054571817e-34, k = 1.380649e-23, c = 299792458.

## 5. Outputs and mutation

`pa11.py` writes `pa11.out`, `pa11.json`; `PA11_MUTATE=1` compares every mechanism with nu_mut and writes
`pa11_MUTATE.out`, `pa11_MUTATE.json`. Any change after this commit goes in `DEPARTURES.md`, committed alone before the
changed step runs.

kappa = 1/2 FITTED. Footings never pooled. Nothing here is the framework's theory. Adopts nothing.
