PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA11 result: no dark medium in the list gives the occupation-number form; the best give the low-acceleration limit only

Criteria: `CRITERIA.md`, committed alone (48ef995e7d) before any mechanism was evaluated. Record check:
`RECORD_CHECK.md` (f5515dddc6). Departure D1 (`DEPARTURES.md`, e06f5bb5b9, committed alone after the first run printed
the mechanism words and stopped in the kill-test block): mpmath for n(x) at Saturn, plus two information-only checks
(I1, I2) that change no word. Script `pa11.py` -> `pa11.out` / `pa11.json`; mutation `PA11_MUTATE=1` ->
`pa11_MUTATE.out` / `.json`. Runtime about 36 s each. No network. POST HOC: the target law is known. Inside Path A the
component is the dark medium.

## Lane word

**LOW-ACCELERATION LIMIT ONLY.** No mechanism reads REPRODUCES THE FORM. The only rows that reach the form (D = 0.0000
dex) are M4c and M5c. Both set the force on baryons equal to the Bose emission weight 1 + n by hand, so they are tagged
FORM INSERTED and count as DOES NOT. On the mutation twin, M4c / M5c read 1.49 dex (DOES NOT), as required.

The shape of the boost does not depend on the footing. Only the M4 length table and the kill-test numbers do, and those
are printed per footing.

## Identities (sympy, and mpmath at 40 digits): all PASS

- nu = 1 + n(x)
- dn/dx = -n(n + 1)
- rho_d = M r_M n (n + 1) / (4 pi r^4)
- x = |Phi_N| / sigma_*^2
- dPhi/dr = G (M + M_d) / r^2 for Phi = Phi_N - sigma_*^2 ln(1 - e^(Phi_N / sigma_*^2))
- the series 1/x + 1/2 + x/12
- nu = 1/2 + coth(x/2) / 2
- n(x) x^10 -> 0

## Per mechanism: word and D = max |dlog10 nu| on 1e-3 <= y <= 1e2

Every D below is the smallest over the frozen scans, which is generous to the mechanism.

| row | D (dex) | word (tags) |
|---|---|---|
| M1a ideal Bose, attractive, test medium, normal phase | 0.178 | DOES NOT |
| M1a same, with condensate M_c <= 0.1 M | 0.146 | LOW-ACC ONLY by the frozen local check; I1 says this is a crossing, not the limit (below) |
| M1b self-gravitating (isothermal closure), normal phase | 0.076 | DOES NOT (frozen check: 0.016 dex off at y = 1e-3) |
| M1b with condensate | 0.073 | DOES NOT |
| M1b z = 1 exactly, condensate present | 0.137 | DOES NOT |
| M2a hole sign (+\|Phi_N\|), test medium | 0.577 | DOES NOT |
| M2b hole sign, self-gravitating | 0.223 | DOES NOT |
| M3a pure phonon, nu = 1 + 1/x (PA1's force) | 0.113 | LOW-ACC ONLY |
| M3b semi-ideal superfluid fraction, s = -1, p = 1 / 2 | 0.085 / 0.086 | LOW-ACC ONLY |
| M3b semi-ideal superfluid fraction, s = +1, p = 1 / 2 | 0.058 / 0.057 | LOW-ACC ONLY |
| M4a static linear response of a mode | 0.769 | DOES NOT |
| M4b symmetrised fluctuation coth(k x / 2), k scanned (best k = 1.76) | 0.050 | LOW-ACC ONLY (POSTULATED RESPONSE); at the low-acceleration match k = 2 the D is 0.082 |
| M4c emission weight 1 + n, omega = sqrt(g_N / l) | 0.000 | DOES NOT for the lane (POSTULATED RESPONSE, FORM INSERTED) |
| M4d classical bath, equipartition 1 + kT / hbar omega | 0.113 | LOW-ACC ONLY |
| M5a harmonic oscillators, static response | 0.769 | DOES NOT |
| M5b pendulum-type oscillators, mass dipole | 0.237 | DOES NOT |
| M5c the susceptibility the target needs, chi0 n(hbar omega / kT) | 0.000 | DOES NOT for the lane (POSTULATED RESPONSE, FORM INSERTED) |

**Mechanism words**, with the smallest D among rows that are not FORM INSERTED:
- M1: LOW-ACC ONLY, 0.073
- M2: DOES NOT, 0.223
- M3: LOW-ACC ONLY, 0.057
- M4: LOW-ACC ONLY, 0.050
- M5: DOES NOT, 0.237

## What each mechanism does, in physics terms

**M1 (attractive ideal Bose medium).** The local fugacity is z e^(+|Phi_N| / sigma^2), so it rises inward.
- The medium piles up in the baryon well. Around a point mass, z_loc reaches 1 at x = c ln(1/z) for any z, so a
  condensed phase always forms near the centre. There is no hole.
- As a test medium it tends to a uniform density far out. I1 measures the far slope d log nu / d log y = -1.49 at
  y = 1e-6, against -0.50. So M1a's pass of the frozen check is a local crossing.
- Self-gravitating (M1b), its far field is the singular isothermal sphere. I1 gives a far slope of -0.496, so the low
  limit is right in the limit with c = 1/2, the one scale.
- At high acceleration M1b gives a power-law excess from its saturated core (nu = 1.00035 at y = 100, against
  1.000045), plus M_c if a condensate is present.
- I2: at c = 1/2 exactly, D = 0.133, and the frozen check at y = 1e-3 fails (not yet asymptotic at r = 31.6 r_M).
- M1's frozen word, LOW-ACC ONLY, therefore stands on two separate grounds: M1a's local check and M1b's limit.

**M2 (the hole sign).**
- Energy +|Phi_N| per unit mass makes the density a Boltzmann (or g_{3/2}) tail e^(-x/c), not the target's
  n(n + 1) / r^4. As a test medium it tends to a uniform density (far slope -1.50).
- Physics that could give the sign:
  - A coupling that repels the medium from baryons while the medium attracts itself and attracts baryons. This is an
    unequal active/passive gravitational pairing between the two sectors.
  - A pressure or gradient term resists compression but does not flip the sign of the potential energy, so it cannot
    supply the sign.
  - A dipolar medium (Blanchet's kind) puts its bound mass at -div P, with the sign set by its susceptibility, not by a
    Boltzmann factor. That is M5's question.

**Inverse test (is the target's density an equilibrium?): IS NOT, for both signs.**
- Boltzmann limit, analytic: d ln rho_target / dx = 4/x - (2n + 1) must equal (-s + beta n) / c for every x, and the
  4/x term has no partner.
- Bose LDA, scanned over rho_Q, c and beta (41^3 each sign): the smallest spread of the implied ln z is 3.79 (s = -1)
  and 4.04 (s = +1), against 1e-3.
- The target makes the enclosed mass an occupation number at energy |Phi_N|. No local density of an isothermal
  ideal-Bose medium does that.

**M3 (two-fluid superfluid, phonon force).**
- The pure phonon force gives nu = 1 + 1/x: right slope and normalisation, no exponential cut (nu = 1.1 at y = 100).
- The fraction the target needs is f_s^(p/2) = x / (e^x - 1), the Planck ratio <E> / kT. It is 0.984 at y = 1e-3,
  0.582 at y = 1 and 4.5e-4 at y = 100.
- A Thomas-Fermi condensate with a thermal cloud (the semi-ideal model) gives f_s = qL / (qL + 1), with L linear in x
  and a hard condensate edge at finite x. With the hole sign that edge gives exactly Newton beyond it (D 0.057), but not
  the Planck shape (best D 0.057 to 0.086, all with scanned constants).
- Cost, printed as frozen: the medium's temperature must be tied to the galaxy's mass (sigma^2 = c sqrt(G M a0)).

**M4 (KMS reading).**
- With omega = sqrt(g_N / l) and one universal bath temperature, the law is exactly the emission weight 1 + n of the
  mode:
  - low acceleration is the classical (Rayleigh-Jeans) regime, nu ≈ kT / hbar omega;
  - high acceleration is the frozen mode, hbar omega >> kT, which gives Newton with a non-perturbative tail.
- Unlike M1 to M3, x then carries no per-galaxy temperature tie.
- What is missing is the coupling. The static linear response of a mode does not depend on T (fluctuation-dissipation,
  and checked for the harmonic oscillator in sympy: chi = 1 / (m omega^2), independent of beta and hbar). So no stated
  coupling in this lane turns the static force into 1 + n.
- The symmetrised weight coth (M4b) reaches 0.050 only as a postulated response.

**M5 (polarised oscillators).**
- Harmonic oscillators give a T-independent susceptibility, so nu is a constant (DOES NOT).
- A medium of hanging (pendulum-type) oscillators has a permanent mass dipole, M_d ∝ r^2, so nu - 1 ∝ 1/y (DOES NOT).
  It matches the mutation twin's limit instead (twin D 0.097).
- What the target needs: |P| = n(x) g_N / (4 pi G). That is a susceptibility chi0 n(hbar omega / kT) carried only by
  thermally excited quanta (the ground state unpolarised), with hbar omega / kT = sqrt(g_N / a0). So the frequency
  must scale as sqrt(g_N) at one fixed length l, in one universal bath (the M4 table). No physics stated here gives a
  susceptibility proportional to n rather than to n + 1/2 or to a constant.

## M4 table: the length l = a0 (hbar / kT)^2 each temperature needs (omega = sqrt(g_N / l))

Ratios are identical on both footings except where H0 enters.

| T | canonical l / L | other ratios (canonical) | named within 1 %? |
|---|---|---|---|
| Gibbons-Hawking at H_Lambda | 2.3562 (= 3 pi / 4) | l / R_dS 6.820; l / (2 pi R_dS) 1.0854; l / (2 pi L) 0.375 | none |
| Gibbons-Hawking at H0 | 1.6133 (alt 2.3562) | l / (c/H0) 5.643 (alt 6.820); l / (2 pi c/H0) 0.898 (alt 1.085) | none |
| Unruh at a0 | 78.96 (= 8 pi^2) | l / (2 pi L) 12.566 (= 4 pi, not on the list) | none |
| Gibbons-Hawking form at the rate sqrt(G rho_Lambda) | 19.74 (= 2 pi^2) | **l / (2 pi L) = 3.1416 = pi** | **COINCIDENCE** (both footings) |
| CMB 2.7255 K | 1.5e-60 (alt 2.2e-60) | all ~1e-60 | none |

The one flag is algebra, not a finding:
- a0 = c^2 / (2L) with kappa = 1/2, and kT = hbar sqrt(G rho_Lambda) / (2 pi), give l = 2 pi^2 L identically.
- That temperature is not the temperature of any horizon of the model.

No row gives a reason for omega = sqrt(g_N / l) with a universal l, and none fixes the 1/2: **kappa stays FITTED**.

## Kill tests

Not graded, because no mechanism reads REPRODUCES THE FORM. The target form's own numbers are printed as information.
Any mechanism that reproduced the form would inherit them.

| test | canonical | alt |
|---|---|---|
| K-a medium inside 100 kpc of 1e11 Msun (r_M = 12.20 / 11.10 kpc) | 7.70e11 Msun = 1.42 x the 5.41 share | 8.52e11 Msun = 1.57 x share |
| K-c extra acceleration at Saturn (x = 830.6 / 755.6) | 1.2e-365 m/s^2 | 4.6e-333 m/s^2 |
| K-d nu at 1 Mpc, 1e14 Msun baryons (y = 0.149 / 0.123) | 3.12 | 3.38 |

- **K-b:** for M1 to M3 the boost is the medium's own Newtonian mass. For M4 / M5 the boost is a bound (polarisation)
  mass, so a medium that also carries the 5.41 share would add its own gravity on top. That is not evaluated, since no
  row passes.
- **K-e:** a faint row 0.1 to 0.2 dex above Newton needs z = 0.28 to 0.51 at y = 0.1 (0.23 to 0.41 at y = 0.01).
  - In M1 / M3, z is pinned at 1 wherever a condensed phase is present, and M1 shows one always forms around a point
    mass.
  - In M4 / M5 the quanta are not conserved (mu = 0), so z = 1 everywhere.
  - So none of the listed media lowers the boost in the faint class.

## Mutation (twin nu = 1 / (1 - e^(-y)))

- Every sqrt-based row fails the twin by 0.65 to 1.51 dex. That includes M4c / M5c at 1.49 dex, so the twin bites the
  form-inserted rows.
- M1a and M5b read LOW-ACC ONLY on the twin: a uniform or dipole medium gives nu - 1 that rises as y^(-3/2) or 1/y.
- No main-run row read REPRODUCES THE FORM, so the twin requirement is met without being needed.

## Left out

- Prior art outside the repository: a separate lane.
- Lean certificates: not run here.
- Non-spherical baryons, time dependence, relativistic completion, and any interacting Bose medium beyond the
  semi-ideal Thomas-Fermi model.
- The frozen low-acceleration check is local at y = 1e-3. I1 supplements it as information.

kappa = 1/2 FITTED. Footings never pooled. Nothing here is the framework's theory. Adopts nothing.
