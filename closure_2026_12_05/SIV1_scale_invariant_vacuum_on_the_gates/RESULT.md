# SIV1 RESULT: the scale-invariant vacuum (SIV) on the record's gates. DEAD AT item 3 (the Solar System)

> **Information only. A test of a published theory, not a proposal to replace the adopted one.** This lane changes no
> row or gate word, relabels nothing and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical
> rho_DE, a0 = 9.3603e-11; alt rho_crit, a0 = 1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a
> gravitating field component, never a particle. The registered Gaia DR4 wide-binary label is UNDECIDED on both
> footings; nothing here reads it as a pass or fail of any theory.

Criteria `FROZEN_CRITERIA.md` (1c00124332, committed alone before any web read or number). Departures D1-D4 in
`DEPARTURES.md`, each committed alone before use. SIV's equations are from arXiv HTML pages read through a summariser
(PROVISIONAL; `FETCH_LOG.md`, `SOURCES.md`) and re-derived in sympy (`siv1_derive.out`: 21 of 21 checks pass). Numbers:
`siv1_grade.out`; twins `siv1_grade_T1.out`, `siv1_grade_T2.out`; gate table `GATES.md`.

Two density cases (D1): **SIV-a** Omega_m 0.315 with bracket 0.25 / 0.35 (frozen); **SIV-b** Omega_m 0.045 / 0.055,
the SIV papers' own no-dark-matter values. A word holds only if it holds at every Omega_m of the case (D4).

## The answer

**DEAD AT item 3, on both cases and both footings.** SIV's own equation of motion makes every bound orbit expand at
adot/a = psi0/tau0 with the orbital speed constant (S2 eqs. 41-59), and the SIV papers apply this term in full to the
Earth-Moon system (0.92 cm/yr). Today that is **2.1e-11 to 2.7e-11 per yr (SIV-a), 4.5e-11 to 4.7e-11 per yr
(SIV-b)**: as an equivalent Gdot/G, **53 to 233 times the record's line of 2e-13 per yr**
(`campaign_fresh_gravity/CFG507_cold_energy_origin/FROZEN_CRITERIA.md:63`) under both mappings and at every Omega_m.
Earth's orbit would grow by 3.2-7.0 m/yr and Mars's by 4.9-10.6 m/yr. Nothing in SIV removes the term inside bound
systems: the SIV papers say matter suppresses scale invariance only as a cosmological statement, give no equation for
it, and compute the lunar term unsuppressed. A screened variant (drift 0) is printed and is not a reading of any source.
The same term is SIV's published mechanism for flat rotation curves (orbital expansion at constant speed over a
galaxy's age, S7), so it cannot be switched off in the Solar System without removing the galaxy claim.

## Item 1: the acceleration scale (informational)

| case | Omega_m | kappa canonical (vs 0.417 +- 0.095) | kappa alt (vs 0.345 +- 0.078) | a0_SIV (eq. 81, m/s^2) |
|---|---|---|---|---|
| SIV-a | 0.25 / **0.315** / 0.35 | 0.470 / **0.410** / 0.379 (pulls 0.56 / 0.07 / 0.40) | 0.407 / **0.340** / 0.306 (pulls 0.80 / 0.07 / 0.50) | 9.55e-11 / 7.54e-11 / 6.61e-11 |
| SIV-b | 0.045 / 0.055 | 0.675 / 0.665 (pulls 2.72 / 2.61) | 0.660 / 0.646 (pulls 4.04 / 3.86) | 2.12e-10 / 2.02e-10 |

- kappa_can = n Omega_L^(3/2) sqrt(pi/6), kappa_alt = n Omega_L^2 sqrt(pi/6), independent of H0 (n = 1, flagged: the
  source says only "n ~ 1"). The record's tabulated 0.410 is reproduced (KA2: 0.4102 at Omega_L 0.685).
- Words: **SIV-a AGREES on both footings; SIV-b DISAGREES on both footings.** kappa - 1/2 is -0.03 to -0.19 (SIV-a),
  +0.15 to +0.18 (SIV-b). SIV gives no kappa = 1/2.
- **Form word: R-EoM NOT AN ALGEBRAIC LAW; R-RATIO ANOTHER ALGEBRAIC LAW (D2).** The equation of motion adds
  (psi0/tau0) v along the velocity. At a system's own radius its size relative to Newton is x = eps r / v: 3e-6 to 3e-5
  for wide binaries, 3.4e-3 at 30 kpc in a 200 km/s disc, 2.3e-3 in a 3 kpc dwarf; it reaches 1 only beyond 8.8 Mpc for
  v = 200 km/s. A constant a0 appears only when the critical-density acceleration g_c is evaluated at the Hubble radius
  instead of the system's radius (S1 eq. 80; at the system's own radius, eq. 75 is eq. 74 with r cancelled, checked in
  sympy). The resulting g = g_N + sqrt(a0 g_N) differs from the record's g^2/(a0 + g) = g_N (in the deep limit both
  give sqrt(a0 g_N); at g_N = a0 SIV gives 2 a0, the record 1.62 a0). The review's galaxy law, eq. 28, is
  g = (k/2 + sqrt(g_N + k^2/4))^2, which tends to a constant k^2 as g_N -> 0. SIV's own rotation-curve paper (S7)
  attributes flat curves mainly to the age-integrated orbital expansion, not to the a0 law. A rotation curve in SIV is
  therefore epoch-dependent; the radial acceleration relation is not an algebraic function of g_N in R-EoM.

## Item 2: a0 against time

SIV's ratio (S3 eq. 16, re-derived): a0(z)/a0(0) = (1+z)^(-3/2) [(1 - Omega_m)(1+z)^(-3/2) + Omega_m]^(-4/3). It falls
with z for Omega_m above 0.25 and rises at Omega_m below 0.25.

| row | SIV-a (0.25 / 0.315 / 0.35) | SIV-b (0.045 / 0.055) |
|---|---|---|
| 2a MUSE-DARK (MDZ1 machinery, both footings identical in word) | EXCLUDES, FRAGILE / **EXCLUDES** (P_S 9.09, grid 3.59-33.4) / EXCLUDES -> **NOT DECIDED** | NO VERDICT (P_S 3.35, grid 0.03-22.1) / NO VERDICT (3.64) -> **NOT DECIDED** |
| 2b AZ2 z 2.33 (measures rho_DE(z), not a kinematic a0) | ratio 0.612 / 0.511 / 0.468, NOT EVALUATED | 1.387 / 1.314, NOT EVALUATED |
| 2c L189Z1 BTFR zero point at z 2-2.5 (prediction only) | Delta -0.23 to -0.36 dex; vs LCDM +0.23 SEPARATES; vs a0 ~ H(z) SEPARATES | Delta +0.12 to +0.14; vs LCDM DOES NOT SEPARATE; vs a0 ~ H(z) SEPARATES |

**Item-2 word: NOT DECIDED on both cases and footings.** At the central Omega_m 0.315 the falling a0 sits 9.1 sigma from
MUSE-DARK's rise as published and above 3 sigma under every frozen bracket (EXCLUDES); at 0.25 one bracket brings it to
2.5 (FRAGILE). The baryons-only case rises like the data but not steeply enough (P_S 3.4-3.6 as published; brackets reach
0.03). The record's own law reads NO VERDICT on the same row (MDZ1). Level pulls (P_L 21-52) are printed, not graded,
because SIV's absolute a0 is read through the simple interpolation it does not use.

## Item 3: the Solar System — FAILS (both cases)

| row | SIV-a (0.25 / 0.315 / 0.35) | SIV-b (0.045 / 0.055) |
|---|---|---|
| 3a adot/a today (per yr) | 2.68e-11 / 2.32e-11 / 2.14e-11 | 4.67e-11 / 4.49e-11 |
| 3a equivalent Gdot/G, M-a / M-n (per yr) | -2.3e-11 / -1.2e-11 at 0.315 | -4.7e-11 / -2.3e-11 at 0.045 |
| 3a factor over the 2e-13 line | 53-134 | 112-233 |
| 3a word | **FAILS** at every Omega_m | **FAILS** at every Omega_m |
| da/dt Moon / Earth / Mars / Saturn at 0.315 | 0.89 cm/yr / 3.46 m/yr / 5.28 m/yr / 33.1 m/yr | 1.79 cm/yr / 6.98 / 10.6 / 66.6 m/yr (0.045) |
| along-track eps*v at Mars | 1.8e-14 m/s^2 | 3.6e-14 m/s^2 |
| 3b S2's letter (static radial anomaly) | R-EoM 0 (PASSES); R-RATIO 4.4e-7 m/s^2 at Mars (FAILS) -> NOT DECIDED (D2) | same, 7.4e-7 at Mars |

Row 3c, lunar budget (FROM THE LITERATURE (PROVISIONAL), at the SIV papers' Omega_m 0.30, SIV term +0.92 cm/yr):
- **SIV's own budget** (tidal 2.85 cm/yr from the length-of-day record, minus 0.33, plus 0.92 = 3.44 against LLR's
  3.83): residual +0.39 cm/yr; the tidal estimate's error is not quoted, so NOT EVALUATED. The SIV authors call it
  about 10 % short. Seen from SIV's side: the length-of-day record leaves room for a non-tidal recession, and the SIV
  term fills most of it.
- **The critique's budget** (LLR fits the tides to about 0.5 %, 38.05 +- 0.2 mm/yr): the SIV term is left over,
  -9.2 mm/yr, about 46 sigma, **WIDENS THE GAP**; with their eq. 4 (SIV keeps v constant, tides keep Kepler's law) the
  lunar angular acceleration becomes -23.7 against -25.80 +- 0.03 arcsec/cy^2 (68-70 sigma, statistical only). The
  critique's own "more than 200 sigma" used r/t with t = 13.8 Gyr, three times SIV's psi0/tau0; this lane uses SIV's.

Equivalent-Gdot readings and other bounds read in S5 (beside, not graded): asteroseismology (1.2 +- 2.6)e-12 per yr is
4 to 8 sigma from SIV-a's equivalent 1.2e-11 to 2.3e-11 (the two mappings). A uniform tidal refit could absorb part of a lunar expansion, but not the planetary
one: SIV expands Earth's and Mars's orbits by metres per year and drifts Mars's mean longitude by kilometres over two
decades (own arithmetic, order of magnitude), where ephemerides fit to metres.

## Item 4: wide binaries — NOT DECIDED (by rule)

- R-EoM: gamma_v = 1.000 (v^2 = GM/r holds at every epoch; the term is 3e-7 to 3e-5 of Newton at 2-30 kAU). Distance
  from the registered reading: -2.19 sigma canonical (1.1375, 0.0629), -2.75 sigma alt (1.1575, 0.0572).
- R-RATIO (g = g_N + sqrt(a0 g_N), no external field, 1.5 Msun): sqrt(g/g_N) = 1.09 / 1.21 / 1.39 / 1.69 / 1.94 at
  2 / 5 / 10 / 20 / 30 kAU (Omega_m 0.315); log-uniform mean 1.376 (+3.8 sigma), 1.573 at 0.045 (+6.9 / +7.3 sigma).
  Not the frozen estimator. SIV's own regime condition (x > 1, low density against critical, S1 eq. 74) puts wide
  binaries deep in the Newtonian regime.
- No SIV wide-binary paper was found.

## The gate table (detail in GATES.md)

| | G0 | G1 | G2 | G3 | G4 | G5 | G6 | G7 | G8 | G9 | G10 | G11 | G12 | G13 | G14 | G15 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SIV | FAILS | ND | ND | NE | PASSES | **FAILS** | NE | ND | NE | NE | NE | NE | NE | NE | NE | ND |
| form B | FAILS | PASSES | FAILS | PASSES | PASSES | PASSES | PASSES | PASSES | PASSES | PASSES | FAILS | FAILS | PASSES | FAILS | PASSES | ND |

ND = NOT DECIDED, NE = NOT EVALUATED. SIV fails where form B passes at G5 only: light follows SIV's null geodesics,
which are those of GR (conformal invariance, derived), while slow matter carries the extra term. G0 fails for both.

## Overall word (frozen rule, D1): **DEAD AT item 3**

Item 2 is NOT DECIDED (not DEAD) in both cases, so the first DEAD in the frozen order is item 3, with its deciding
number: equivalent |Gdot/G| = 1.2e-11 to 2.3e-11 per yr at Omega_m 0.315 (58-116 times the 2e-13 line); at least 53
times the line anywhere in either case. G5 is the only gate that would also kill it.

## Known answers and twins

- KA1: lambda = constant gives Newton's equation exactly (sympy residuals 0). With lambda constant the masses are constant
  and the extra term vanishes, so GR's weak field is recovered.
- KA2: kappa_can = 0.4102 at Omega_L 0.685, n = 1 (the record's 0.410). Also reproduced: the source's a0(z) ratios at
  Omega_m 0.3 (0.789 at z 1, 0.584 at z 2; the paper says about 79 % and 58 %), its slope at z = 0, the lunar
  0.92 cm/yr, and MDZ1's own case-L row through the imported machinery (P_S 5.29, grid 0.08-25.91).
- **T1 (planted wrong sign):** adot/a and every lunar residual change sign (lunar angular acceleration -23.7 -> -27.9);
  **no word changes.** As stated in advance, row 3a is two-sided. Row 3c's budgets are also magnitude-like: a contracting
  orbit leaves the critique's budget off by the same 46 sigma. So the twin biting on the Solar-System *word* was not
  achievable with these rows; it biting on the signs was. This is a property of the test, not of SIV.
- **T2 (planted constant a0):** row 2a reads NO VERDICT (MDZ1's own result) and changes SIV-a's row word at every
  Omega_m (EXCLUDES / EXCLUDES, FRAGILE -> NO VERDICT). It does not change SIV-b's (NO VERDICT both), so **SIV-b's item 2
  carries the flag TWIN DID NOT BITE**: MUSE-DARK cannot tell the baryons-only SIV from a constant a0.

## What SIV would and would not give the record

- **Would:** a published route in which a0 is tied to H0 and Omega_m with no free coefficient, and its kappa falls in the
  measured window on both footings at Omega_m 0.25-0.35 (0.410 canonical, 0.340 alt at 0.315). It is the only one of the
  routes on the owner's list with that property. It also has c_T = c and no dark component in its galaxy papers.
- **Would not:** kappa = 1/2. SIV's kappa depends on Omega_m (0.38-0.47 canonical across 0.25-0.35), so the coefficient
  becomes a density parameter rather than a fixed number. In SIV's own no-dark-matter reading (Omega_m 0.045-0.055) it
  is 0.65-0.68 and outside the measured window on both footings. Its a0 changes with time (falling with z at
  Omega_m 0.315, against form B's constant a0 and MUSE-DARK's rise).
- **Cost:** (1) a secular expansion of every bound orbit 53-233 times the record's Gdot line, the same term SIV uses for
  rotation curves; (2) the constant a0 needs g_c taken at the Hubble radius, a step the source states and does not
  justify. Without it, SIV's term at a galaxy's own radius is 0.2-0.7 % of Newton; (3) lambda(t) fixed by an imposed
  gauge condition (G0); (4) lensing equal to baryons-only GR while dynamics differs (G5); (5) nucleosynthesis fits that
  keep a non-baryonic share (G7); (6) no CMB computation.
- Nothing here changes the record's statement that no rule on record gives kappa = 1/2.

## What was read and what was not

Read (HTML, PROVISIONAL): 2302.06206 (three reads), 2310.16913, 2409.11425, 2311.14569 (four reads, whole text),
2403.08759 (first 100k characters), 2007.00654 (critique, full text), 2204.13560 (abstract). NOT READ: any PDF or
journal version; 1710.11425 in this lane; 2001.04978, 2410.21379, 1811.03495, 2110.09037 and other SIV papers (titles or
snippets only); any SIV paper on wide binaries, the CMB, lensing or the tensor speed (none found); any reply by the SIV
authors to the 2020 critique (none found). Full list in `FETCH_LOG.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
