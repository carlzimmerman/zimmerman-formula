PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA11 result (target = the RAR fitting function 1/(1 - exp(-sqrt y)), which is NOT the record's law): no dark medium in the list gives its occupation-number form; the best give the low-acceleration limit only

**Read first.**
- Target = the RAR fitting function 1/(1 - exp(-sqrt y)), which is NOT the record's law. The record's law is
  nu = 1/2 + sqrt(1/4 + 1/y), i.e. g^2 / (a0 + g) = g_N. Its nu - 1 falls as 1/y at high acceleration, not as exp(-sqrt y).
- The lane's brief and CRITERIA.md section 0 called this target the record's law. That was wrong; departure D2
  (`DEPARTURES.md`, 921b852fc1) corrects it.
- The lane is finished on the frozen target. Beside each word sits, **as information only and post criteria**, the same
  metric against the record's law (`pa11_D2_record.out` / `.json`).
- **The occupation form alone carries no content.** Any nu > 1 can be written as 1 + n(x) with x = ln(nu / (nu - 1)),
  checked to 3e-15 on the grid. The record's law is 1 + n(2 arsinh(sqrt(y) / 2)) (checked to 4e-16). What this lane
  tests is whether a stated medium gives x = sqrt(y) together with the Bose form.

Criteria: `CRITERIA.md`, committed alone (48ef995e7d) before any mechanism was evaluated. Record check:
`RECORD_CHECK.md` (f5515dddc6).

Departures (`DEPARTURES.md`):
- D1 (e06f5bb5b9): mpmath for n(x) at Saturn; information-only checks I1 and I2. No word changes.
- D2 (921b852fc1): the target relabel above, and the information-only run against the record's law.

Script and outputs:
- `pa11.py` -> `pa11.out` / `pa11.json`
- mutation run, `PA11_MUTATE=1` -> `pa11_MUTATE.*`
- D2 run, `PA11_TARGET=record` -> `pa11_D2_record.*`

About 36 s per run. No network. No Lean. POST HOC: the target function is known. Inside Path A the component is the dark
medium.

## Lane word (on the frozen target, the RAR fitting function)

**LOW-ACCELERATION LIMIT ONLY.** No mechanism reads REPRODUCES THE FORM.

- Only two rows reach the target exactly (D = 0.0000 dex): M4c and M5c. Both set the force on baryons equal to the Bose
  emission weight 1 + n by hand. They are tagged FORM INSERTED and count as DOES NOT.
- On the mutation twin, M4c and M5c read 1.49 dex (DOES NOT), as the criteria require.
- The shape of the boost does not depend on the footing. Only the M4 length table and the kill-test numbers do.

## Identities (sympy, and mpmath at 40 digits; all PASS, for the RAR fitting function)

- nu = 1 + n(x)
- dn/dx = -n(n + 1)
- rho_d = M r_M n (n + 1) / (4 pi r^4)
- x = |Phi_N| / sigma_*^2
- dPhi/dr = G (M + M_d) / r^2
- the series 1/x + 1/2 + x/12
- nu = 1/2 + coth(x/2) / 2
- n(x) x^10 -> 0

## Per mechanism: D = max |dlog10 nu| on 1e-3 <= y <= 1e2

Every D is the smallest over the frozen scans, which is generous to the mechanism. The last column is INFORMATION ONLY
(D2, post criteria): the same metric and scans against the record's law 1/2 + sqrt(1/4 + 1/y). It carries no word.

| row | D vs RAR fitting function (dex) | word (tags) | D vs record's law, info (dex) |
|---|---|---|---|
| M1a ideal Bose, attractive, test medium, normal phase | 0.178 | DOES NOT | 0.184 |
| M1a with condensate M_c <= 0.1 M | 0.146 | LOW-ACC ONLY by the frozen local check (I1: a crossing, not the limit) | 0.152 |
| M1b self-gravitating, normal phase | 0.076 | DOES NOT | 0.089 |
| M1b with condensate | 0.073 | DOES NOT | 0.074 |
| M1b z = 1 exactly, condensate present | 0.137 | DOES NOT | 0.134 |
| M2a hole sign, test medium | 0.577 | DOES NOT | 0.577 |
| M2b hole sign, self-gravitating | 0.223 | DOES NOT | 0.224 |
| M3a pure phonon 1 + 1/x (PA1's force) | 0.113 | LOW-ACC ONLY | 0.097 (PA1's number) |
| M3b semi-ideal fraction, s = -1, p = 1 / 2 | 0.085 / 0.086 | LOW-ACC ONLY | 0.071 / 0.070 |
| M3b semi-ideal fraction, s = +1, p = 1 / 2 | 0.058 / 0.057 | LOW-ACC ONLY | 0.054 / 0.054 |
| M4a static linear response | 0.769 | DOES NOT | 0.769 |
| M4b coth(k x / 2), k scanned | 0.050 (0.082 at k = 2) | LOW-ACC ONLY (POSTULATED RESPONSE) | 0.059 |
| M4c emission weight 1 + n(sqrt y) | 0.000 | DOES NOT for the lane (POSTULATED RESPONSE, FORM INSERTED) | 0.020 |
| M4d classical bath 1 + kT / hbar omega | 0.113 | LOW-ACC ONLY | 0.097 |
| M5a harmonic oscillators, static response | 0.769 | DOES NOT | 0.769 |
| M5b pendulum-type oscillators, mass dipole | 0.237 | DOES NOT | 0.237 |
| M5c susceptibility chi0 n(hbar omega / kT) | 0.000 | DOES NOT for the lane (POSTULATED RESPONSE, FORM INSERTED) | 0.020 |

**Mechanism words**, with the smallest D among rows that are not FORM INSERTED:

| mechanism | word | D vs RAR fitting function (dex) | D vs record's law, info (dex) |
|---|---|---|---|
| M1 | LOW-ACC ONLY | 0.073 | 0.074 |
| M2 | DOES NOT | 0.223 | 0.224 |
| M3 | LOW-ACC ONLY | 0.057 | 0.054 |
| M4 | LOW-ACC ONLY | 0.050 | 0.059 |
| M5 | DOES NOT | 0.237 | 0.237 |

Against the record's law, no row that is not FORM INSERTED comes within 0.01 dex. A row written as 1 + n(x) with
hbar omega / kT = 2 arsinh(sqrt(g_N / a0) / 2) would match it exactly. By the note above, that would again be the form
inserted by hand.

## What each mechanism does, in physics terms

**M1 (attractive ideal Bose medium).**
- The local fugacity z e^(+|Phi_N| / sigma^2) rises inward. The medium piles up in the well, and a condensed phase always
  forms near a point mass. There is no hole.
- As a test medium it tends to a uniform density far out. The far slope d log nu / d log y is -1.49 at y = 1e-6 (I1),
  so M1a's pass of the frozen check is a local crossing.
- Self-gravitating (M1b), the far field is the singular isothermal sphere. The far slope is -0.496, so the
  low-acceleration limit is right with c = 1/2.
- At high acceleration M1b gives a power-law excess from its saturated core: nu = 1.00035 at y = 100.
- I2: at c = 1/2 exactly, D = 0.133.
- M1's frozen word stands on M1a's local check and on M1b's limit.

**M2 (hole sign, energy +|Phi_N| per unit mass).**
- The density is a Boltzmann or g_{3/2} tail e^(-x/c), not the target's n(n + 1) / r^4.
- Physics that could give the sign:
  - A coupling that repels the medium from baryons while the medium attracts itself: an unequal active/passive pairing
    between the sectors.
  - A pressure or gradient term only resists; it cannot flip the sign.
  - A dipolar medium (Blanchet's kind) sets the sign of its bound mass by its susceptibility, which is M5's question.

**Inverse test: IS NOT, both signs.** The question is whether the target's density is an isothermal equilibrium.
- Boltzmann limit, analytic: d ln rho / dx = 4/x - (2n + 1) has an unmatched 4/x term.
- Bose LDA: the smallest spread of the implied ln z is 3.79 (s = -1) and 4.04 (s = +1), against 1e-3.
- Information, against the record's law's density: 1.99 and 6.67, also IS NOT.

**M3 (two-fluid phonon force).**
- 1 + 1/x has the right low-acceleration limit and no high-acceleration cut.
- The fraction the target needs is x / (e^x - 1).
- A semi-ideal Thomas-Fermi fraction has a hard edge instead. It reaches 0.057 only with scanned constants and with the
  temperature tied to the galaxy's mass.

**M4 (KMS reading).**
- With omega = sqrt(g_N / l) and one universal bath, the target is the mode's emission weight 1 + n:
  - low acceleration is the classical regime;
  - high acceleration is a frozen mode.
- No stated coupling gives that weight. A mode's static linear response does not depend on T; sympy checks this for the
  harmonic oscillator, chi = 1 / (m omega^2), independent of beta and hbar.
- coth reaches 0.050 only as a postulated response.

**M5 (polarised oscillators).**
- Harmonic oscillators give a constant nu.
- Hanging (pendulum-type) oscillators give a permanent dipole, nu - 1 ∝ 1/y. That matches the mutation twin's limit
  instead (twin D 0.097).
- What the target would need: a susceptibility proportional to n, carried only by excited quanta. No stated physics
  gives it.

## M4 table: the length l = a0 (hbar / kT)^2 each temperature needs (omega = sqrt(g_N / l); pure ratios, the same on both footings except where H0 enters)

| T | canonical l / L | other ratios (canonical) | named within 1 %? |
|---|---|---|---|
| Gibbons-Hawking at H_Lambda | 2.3562 (= 3 pi / 4) | l / R_dS 6.820; l / (2 pi R_dS) 1.0854; l / (2 pi L) 0.375 | none |
| Gibbons-Hawking at H0 | 1.6133 (alt 2.3562) | l / (c/H0) 5.643 (alt 6.820); l / (2 pi c/H0) 0.898 (alt 1.085) | none |
| Unruh at a0 | 78.96 (= 8 pi^2) | l / (2 pi L) 12.566 (= 4 pi, not on the list) | none |
| Gibbons-Hawking form at the rate sqrt(G rho_Lambda) | 19.74 (= 2 pi^2) | **l / (2 pi L) = pi** | **COINCIDENCE** (both footings) |
| CMB 2.7255 K | ~1.5e-60 | ~1e-60 | none |

The one flag is algebra: a0 = c^2 / (2L) with kappa = 1/2, and that temperature belongs to no horizon of the model. No row
gives a reason for a universal l, and none fixes the 1/2. **kappa stays FITTED.**

## Kill tests (not graded: no mechanism reads REPRODUCES THE FORM)

Below are the RAR fitting function's own numbers, as information. They are not the record's law's numbers.

| test | canonical | alt |
|---|---|---|
| K-a medium inside 100 kpc of 1e11 Msun | 7.70e11 Msun = 1.42 x the 5.41 share | 8.52e11 Msun = 1.57 x share |
| K-c extra at Saturn | 1.2e-365 m/s^2 | 4.6e-333 m/s^2 |
| K-d nu at 1 Mpc for 1e14 Msun | 3.12 | 3.38 |

- **K-b:** for M1 to M3 the boost is the medium's own mass. For M4 and M5 a medium that also carries the 5.41 share
  would add its own gravity on top; this is not evaluated.
- **K-e (faint class):** dropped under D2. It is not restated for the record's law in this lane.

## Mutation (twin nu = 1 / (1 - e^(-y)))

- Every sqrt-based row fails the twin by 0.65 to 1.51 dex, including M4c and M5c at 1.49 dex.
- M1a and M5b read LOW-ACC ONLY on the twin.
- No main row read REPRODUCES THE FORM.
- The twin output prints an infinite x in the D2 note at y = 100, where the twin equals 1 in double precision.

## Left out

- Prior art: a separate lane.
- Lean: not run.
- Non-spherical baryons, time dependence, relativistic completion, and interacting Bose media beyond the semi-ideal
  model.
- The frozen low-acceleration check is local at y = 1e-3; I1 supplements it.
- No mechanism was re-derived for the record's law. The D2 column only re-scores the same mechanisms.

kappa = 1/2 FITTED. Footings never pooled. Nothing here is the framework's theory. Adopts nothing.
