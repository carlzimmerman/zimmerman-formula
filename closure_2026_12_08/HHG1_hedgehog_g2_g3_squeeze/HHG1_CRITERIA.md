# HHG1 frozen criteria: can a form-B-class screen at the wide-binary scale keep the planets clean?

2026-12-08. Committed alone, before any code, run or output of this lane. Origin of the brief: owner decision 2026-12-08a
("No, keep pushing", origin 5a82cde42d). Inputs read only, pinned at origin 8986a04b75: P4R1 (95a814004c), PAL1
(3dfe052207), ARA6 (`closure_2026_12_03/ARA6_form_b_screen_moved/`), C6 (`covariant_push_2026_10_22/C6_literal_cassini/`),
RTS1 (`closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md`), X15 / KFR1 / KFR2 /
MVS1 / MVS2, SBC1, GTL1 (the G2 line), neon_push review section 28 (Neon's SCR-NG1).

Information only. No gate word changes; any move is the owner's. kappa = 1/2 and 5.41 FITTED. Footings never pooled
(canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2). The law is nu = 1/2 + sqrt(1/4 + 1/y), i.e. g^2/(a0 + g) = g_N.
Cold dark energy is a gravitating field component, never a particle. Nothing adopted.

## 0. Hand estimates made before this file (stated so they are not mistaken for results)

Worked by hand while reading the record, before any code: GM_sun/L*^2 at L* = 0.09 pc is about 1.7e-11 m/s^2
(Mars about 1.2e4 x its line); in the form-B class the Sun's planets cap the charge density beyond Saturn at about
2.3e-5 a0/AU (canonical), so the Sun-mass field stays below the law out to about 30 kAU, at about 2 % / 5 % / 14 % / 48 %
of the law's anomaly at 2 / 5 / 10 / 20 kAU (isolated). The lane computes these; the words below do not depend on
whether the hand numbers are right.

## 1. Step 1, the hedgehog (diagnosis and REST / MOVING numbers)

A1. Derive (sympy, residual 0) from RTS1's static weak-field limit, -|grad Phi|^2/2K + P.grad Phi - W(K|P|) -
gamma_L F(Pi) - rho Phi, Pi = div P, which term makes the interior anomaly constant: inside L*, with |P| << a0,
gamma_L grad F'(Pi) balances grad Phi_N, so Pi = -(2/L*^2)(Phi_N - c) and P = (G M / L*^2) r-hat. State the radius out to
which it holds (where the hedgehog meets the law, L*^2/r_M) and that the a0-independence makes it the same on both
footings.

A2. REST numbers: G M_sun / L*^2 at L* = 0.09 pc, at ARA6's L*-hat (0.0887 / 0.0906 pc), at the band top (0.130 / 0.133),
and at 24 pc; ratios to Mars 1.40e-15, Saturn 6.9e-15, Earth 8.6e-15 m/s^2 (ARA6's lines).

A3. MOVING numbers, read from the record (no new solve): X15 / KFR1 L2 (linear, beta = 0, any mu_K: a source moving
through its clock carries P = 0, Newtonian Phi, outside R_A); MVS1 (P9, mu_K in the operator: supply-limited core);
MS3 (mu_K = 0 bracket, at 21.7-24.6 pc only); CQ2 V3S-MOVE / MVS1 (moving wide binary gamma_v - 1).

A-word, per footing: **CHEAPEST FLIP OPEN** if the record has a reading in which the Sun's hedgehog is absent at Mars
(under its line) while a DR4 wide binary keeps a boost that could reach Arm A's band; **CHEAPEST FLIP CLOSED** if every
reading that clears Mars also removes the binaries' boost (or does not clear Mars); **NOT EVALUABLE** if the record does
not contain the needed numbers. G2's line is GTL1's: gamma_v inside Arm A's band, 1.1614-1.1814 canonical,
1.1917-1.2267 alt.

## 2. Step 2, the screen search (Neon's SCR-NG1, corrected)

Classes.
- **C-N (Neon's class):** U(x, Pi) = W(a0 x) + G(x, Pi) Theta(Pi), x = K|P|/a0, G jointly convex, G(x, 0) = 0, one-sided
  (Pi <= 0: no screen, SBC1), c_T = 1, FRW-vanishing.
- **C-B (the form-B class):** the subclass G = F(Pi), x-independent, F convex, F = 0 for Pi <= 0, any shape (form B's
  quadratic, the Pi^6 blend's one-sided version, saturating, capped, yield-stress members all included).

Every constraint used must be a derived NECESSARY condition of its gate (an outer approximation). Derivations required:
- **T1 (exact, any U, any geometry, embedded, nonlinear):** the monopole of the anomaly at radius R equals
  (K / 4 pi R^2) times the charge integral of Pi over the ball of radius R (from the Poisson equation; the uniform
  external field has no flux). This makes G3 (counted as the record's grader counts the hedgehog, the monopole at the
  planets' semi-major axes) a set of linear rows on the charge.
- **T2 (monotone-stress lemma, C-B, static, isolated, spherical, mu_K = 0):** with sigma in dF(Pi) (sigma >= 0), the
  radial EL is sigma' = p^2/(a0 - p) - g_N (units a0, K = 1). Before the first radius r_t at which sigma' >= 0, sigma is
  strictly decreasing and positive, so Pi >= 0 and Pi is nonincreasing (monotone graph of dF). sigma' >= 0 needs
  p >= p_law or p <= p_neg; the second is excluded by Pi >= 0.
- **T3 (the LP):** unknowns are shell averages of Pi on a grid from Earth's orbit outward; rows: the three planet rows
  (T1), Pi >= 0 and nonincreasing up to r_t (T2), and the crossing row q(r_t) >= f r_t^2 p_law(r_t). Infeasible for
  every r_t on the grid of an interval => certified on that interval (a Farkas certificate, checked in exact rationals;
  the continuous-range step uses that the charge bound and r^2 p_law are both increasing in r).

Reduction R1 = C-B, static, isolated, spherical Sun-mass star at mu_K = 0. R1 is NOT the gate: the gate's binaries sit in
the Milky Way's field (x_e about 0.66), span pair masses, and are graded through the pooled estimator. R1 is stated as
a reduction, never as the gate word.

Lines (per footing):
- R* (law crossing, f = 1): the largest radius such that the certificate proves p < p_law on [1 AU, R*].
- R*_A (f = f_A, the fraction of the law's anomaly that Arm A's band's low edge needs): f_A = (lo - 1)/(centre - 1) =
  0.1614 / 0.1714 canonical, 0.1917 / 0.2092 alt.
- E(r): the LP's maximum of p(r) (the envelope), and E / p_law at 2, 3, 5, 7, 10, 15, 20, 30 kAU.

R1 word, per footing: **SCREENED THROUGH THE DR4 RANGE** if R*_A >= 30 kAU; **SCREENED IN PART** if 2 kAU < R*_A < 30 kAU
(the radius printed); **NOT SCREENED** if R*_A <= 2 kAU.

**Lane words (the brief's), per class (C-N, C-B), per footing, per G6 cell (central: P4R1 floor 18.10 / 19.30 pc;
corner: no floor):**
- **FEASIBLE:** an explicit U is exhibited and a direct static solve verifies the planets (Mars, Saturn, Earth),
  Cassini Q2, the DR4 template (ARA6's binned shape and gamma-hat inside Arm A's band) in the Milky Way's field, and the
  full SPARC RAR (G10, outer points included), with G1, G4, G8 read and G6 read per cell.
- **INFEASIBLE:** a certificate whose every row is a proven necessary condition of its gate IN THE GATE'S OWN STATE
  (embedded, the pair masses and estimator G2 uses), checked in Lean.
- **NOT EVALUABLE:** otherwise. In particular an R1 certificate alone gives NOT EVALUABLE at the gate level, with R1's
  word printed beside it.
G6 only adds rows; a certificate that does not use G6 gives the same word in both cells, and this is stated.

## 3. Checks (all must pass before any word is read)

- **K0 known answers:** (a) the law: this lane's nu equals `closure_2026_11_19/UDP1_udg_population_host_field/udp1.py`'s
  `nu` to 1e-12 on y in [1e-4, 1e4]; (b) C6: G M_sun/(24 pc)^2 / 1.40e-15 = 0.173 (to 0.002); (c) ARA6: Mars ratio at
  L*-hat canonical 12661 (to 0.5 %), read from `ara6_results.json`.
- **K1:** the LP envelope at every grid r_t equals the best of the three two-planet analytic bounds (pairs E-M, E-S,
  M-S, step profile) to 1e-9 relative, and an explicit feasible step profile attains it (the bound is tight in the LP).
- **K2 (direct solve, R1):** two explicit C-B members are solved directly (radial ODE boundary-value problem, shooting):
  form B's quadratic F at a G3-clean L* (12 pc) and a capped member F'(Pi) = gamma Pi/(1 - Pi/Pi_k) with Pi_k chosen
  G3-clean. Each must satisfy the planet rows it was built for, and lie under E(r) at every radius up to R*
  (max of p/E <= 1 + 1e-6). The quadratic member must reproduce the hedgehog G M/L*^2 at Mars to 1e-3.
- **Controls:** (C1) drop G2 (no crossing row): FEASIBLE, witness form B's own F at 25 pc (Mars 0.159 of its line in
  R1); (C2) drop G3 (no planet rows): FEASIBLE, witness the law (F = 0); ARA6's v3s at 0.09 pc is printed beside with its
  R1 p / p_law at the DR4 radii (under GTL1's line it is already below Arm A's band, gamma-hat 1.1575 / 1.1775, so it is
  not a G2 witness; this is a correction to the brief's control, stated here before any run).
- **MUTATE:** remove the three G3 rows from the certificate; its check must FAIL (the LP becomes feasible at every r_t,
  the Farkas check rejects the stripped multipliers), exit 1.
- **Lean:** `HHG1.lean` certifies (i) the REST numbers' order-of-magnitude inequalities, (ii) the per-interval
  certificate inequalities of R* and R*_A per footing in integers (rational lower bounds on p_law checked by the
  quadratic g^2 - g_N g - g_N <= 0), (iii) the words; exit 0. `HHG1_MUTATE.lean` flips one word; exit 1.

## 4. Compute and rules

Single thread (OMP_NUM_THREADS=1 nice -n 15), one job at a time, no large files, no downloads. scipy linprog (HiGHS) for
the LP. Commits with explicit paths only. Departures, if any, go to DEPARTURES.md, committed alone before the numbers
they affect, marked POST RESULT when they are.
