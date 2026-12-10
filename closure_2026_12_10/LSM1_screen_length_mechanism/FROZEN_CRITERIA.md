# LSM1 FROZEN CRITERIA — what physical process could set the screen length L*?

Lane LSM1, 2026-12-10. Carl's decision (2026-12-10): find the mechanism that sets L*, because a mechanism is the
whole point. Committed alone, before any script or number of this lane. Information only: adopts nothing, changes no
gate word. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED unless Carl decides otherwise. Footings never pooled. Cold
dark energy is a gravitating field component. DRV1's files are not edited; if anything is found, a patch proposal
`LSM1_SPINE_PATCH.md` is left for the session that owns DRV1.

## 1. Where the record stands (read before freezing; not blind)

- SKY1 (origin 3fa3c90a7c): the screen's key is in action (A), the stiffness term gamma_L F(Pi), gamma_L = K L*^2/2.
  Linear kernel about a host field x0 = g_e/a0: chi/rho = m/(1 - m + q^2 m/2), q = k L*. Cloud length
  lambda_par = L*/sqrt(2 x0 (x0 + 2)), lambda_perp = L*/sqrt(2 x0). L* itself is an independent coupling: (E1)-(E4)
  and the Bianchi identity hold for every gamma_L >= 0. mu_K L* = 1 "allowed but a new postulate".
- HFX1: L* window [21.8, 270.5] pc canonical, [22.9, 270.5] pc alt (G6 below, LMAX of G12/G16 above). Forced-constant
  alphabet search: L* NUMEROLOGY-LEVEL (every random window of that width is hit). Body-keyed forms using each body's
  own r_M (gamma = 1/2) never passed; the alt zero-fit member uses the Sun's and Pal 4's masses as universal lengths.
- BST1: self-consistency closures fix no constant (L*: Sun / Pal 4 give disjoint c).
- KMS1 / KSD1: a motion screen (relaxation time tau = 1/H0 or c/a0) replaces L* and ties form B on the 17 gates, but
  satellites cannot hold their own clock (R_A / r_1/2 = 6e-5 to 0.010), so the motion key makes the MW dSphs Newtonian,
  1.2 dex below their observed dispersions.
- PA4 (Path A, quarantined): superfluid breakdown radius r_b is low by 2e4 against L* and has the opposite sense (law
  inside, Newton outside).
- mu_K record bounds (SLR1 wall W1, census rows cited there): cosmology needs mu_K >= 198 /Mpc (cold by z 3400) and
  >= 8.89e6 /Mpc at BBN (>= 2.30e6 if the stiff energy equals all radiation); galaxies need mu_K <= 1.00 / 0.77
  (KiDS host-free), <= 7.08 / 5.62 (SPARC), Saturn <= 6.22e3 /Mpc. "One constant cannot do both."
- QX17 / RTS1 [R28]: the weak static limit is div[mu grad Phi] + mu_K^2 Phi = 4 pi G rho_b (the held clock's
  Helmholtz term).
- G2: MUT1's `g2_grade` (bins chi2 = the binned raw-DR4 reading; S4 / EXT = Arm A pooled), FRZ1's grader. RAW2 raw
  reading gamma-hat 1.0683 +- 0.0339 / 1.0757 +- 0.0333 (UNDECIDED both), printed beside, never graded.

## 2. What "forced" means

L* (or a law L*(environment)) is FORCED iff it follows from action (A)'s equations plus record-fixed quantities
(G, c, a0 per footing, rho_DE, H0, the record's mu_K bounds, measured properties of the body and its environment)
with **no new free constant**. A pure number counts as forced only if it comes out of a derivation (not chosen).
Trading L* for a different fitted number (a sound speed, a particle mass, a tie coefficient) is **not** a mechanism.

## 3. Candidates (look-elsewhere count 5 families; 11 forced members listed in advance)

| id | candidate | forced value / law to compute | grade with |
|---|---|---|---|
| M1 | khronon mass: L* = c_mu / mu_K | c_mu = 1 (the only forced tie): map the record's mu_K bounds to L*; members M1a L* = 1/(8.89e6 /Mpc), M1b 1/(2.30e6 /Mpc), M1c 1/(198 /Mpc), M1d 1/(7.08 /Mpc canonical, 5.62 alt). Also the c_mu interval that the bounds plus the G window would need | MUT1 `evaluate` (step at L, both footings) |
| M2 | dynamical / self-consistent screen inside (A) | (i) the nonlinear switch size gamma_L Pi around a point mass and a galaxy-like phantom density (is any nonlinearity of order 1 anywhere a gate body lives? if so, it sets a mass scale); (ii) r_screen(M, g_ext) from SKY1's kernel with the local total field x = sqrt(x0^2 + (r_M/r)^4) (self-consistent radius r = lambda(x(r))), isolated limit (QX17C: L*); (iii) does one universal L* reproduce the graded rows (record native solves C6, CQ2, D10, cited) and what does it predict for the dwarfs: lambda(x) / r_1/2 for KSD1's six MW satellites across the L* window | record natives (cited); diagnostic for dwarfs |
| M3 | medium-set length (Jeans / relaxation) | L*_J = c_s sqrt(pi / (G rho_env)). (i) is c_s forced by the record? (dust: c_s = 0; forest and H6 give upper bounds only); (ii) with c_s calibrated so L*_J(solar neighbourhood) = 25 pc (a new fitted constant), the environment law L* proportional to rho_env^(-1/2); environments frozen here: Sun / WB rho = 0.084 Msun/pc^3 (local baryons, McKee et al. 2015), Pal 4 at 109 kpc rho = 3.4e-6 Msun/pc^3 (hot halo n = 1e-4 cm^-3, mu 1.4), MW dSphs: their own mean baryon density inside r_1/2 (KSD1's M_b, r_1/2); (iii) the zinger at fixed acceleration: enclosed mean density rho_bar = 3 g / (4 pi G r) | MUT1 `evaluate` for the Sun / WB / Pal 4 environments (G1, G2, G3, G6); dwarfs: L*_J / r_1/2 diagnostic; G12 line: rho_min for L*_J <= LMAX |
| M4 | cosmological running: L* from a0, c, G, H0, rho_DE (a0's own origin) | the lengths these constants make (c^2/a0, c/H0, c/sqrt(G rho_DE)) and the pure number each needs to reach 25 pc; the redshift law it would imply (L* proportional to 1/a0(z)) | ratio only (any member needing an unforced pure number is not forced) |
| M5 | what the record's action already implies | (a) KMS1 motion screen (cite KMS1 / KSD1; is a relaxation term in (A)? SKY1 M1 says no dissipation); (b) the clock's accretion radius R_A = 2 G M / w^2 (KSD1) as the screen: Sun at w = 230 km/s (member M5b, body-keyed step at R_A, gamma = 1); (c) PA4's superfluid breakdown radius (cite); (d) rule 6's R_3 (about 100 kpc for the MW) as a length | MUT1 `evaluate` for M5b; others cited |

Members graded with MUT1's code (11): M1a, M1b, M1c, M1d, M3-env (two density readings: baryons as frozen above;
cold component at its cosmic mean 5.41 x rho_b,bar for every body, which gives one universal L* = form B's), M5b,
plus control K0 = form B (L* = 25 pc) and K0b = the record's AQUAL (no screen). Each member is graded on both
footings; G1, G2, G3, G6, G12, G16 are the rows read; the full 17-word tally is printed.

## 4. Words

- **MECHANISM FOUND**: some candidate forces L* (or its environment law) with no new free constant and its graded
  row is no worse than form B's (10 / 5 / 2 / 0) on a footing. Reported to Carl before anything is adopted.
- **MECHANISM WITH COST**: forced, but it breaks a gate form B passes, or it needs a new free constant; say which.
- **NO MECHANISM**: every candidate closes, with the reason.
- **NOT EVALUABLE**: a step above cannot be completed.

Per candidate the word is one of FORCED-PASSES / FORCED-BREAKS (name the gate) / TRADES A CONSTANT (name it) /
NOT IN THE ACTION / NUMEROLOGY. The lane word is the strongest candidate word.

## 5. Controls and MUTATE

- K0: MUT1 `evaluate(FORM_B)` = FRZ1's row (10 / 5 / 2 / 0) on both footings.
- K1: SKY1's lambda_par / lambda_perp at x0 = 2.48 / 2.05 reproduced (0.212 / 0.245 L* along).
- K2: 1/mu_K at 198 /Mpc and 8.89e6 /Mpc = 5051 pc and 0.112 pc (SKY1's bracket).
- MUTATE: (a) plant a fake "forced" mu_K = 4e4 /Mpc (1/mu_K = 25 pc): M1 must then read FORCED-PASSES (the test can
  see a mechanism); (b) flip the Jeans exponent (L proportional to rho^(+1/2)): the M3 dwarf diagnostic must change
  side (the test can see the sign).
- Lean (library file `LSM1.lean`, `lake env lean`, no lakefile edit): the algebra used (mu_K bounds map to L* outside
  the window; Jeans length strictly decreasing in density; enclosed mean density at fixed g strictly decreasing in r;
  gamma_L Pi bound; lambda monotone in x). 0 sorry, standard axioms; MUTATE twin must fail. No Lean run while another
  lane's Lean build runs (check ps).

## 6. By-hand guess (written before any script)

- M1: FORCED-BREAKS. With c_mu = 1, BBN gives L* <= 0.11 pc (G6 fails by ~200x; the Sun and binaries screened, so G1
  passes), the galaxy bound gives L* >= 140 kpc (SPARC screened: G12 / G16 not graded, G10a broken). The G window
  needs mu_K about 4e3-5e4 /Mpc, which violates both sides; c_mu would have to be >= 190 or <= 2e-3.
- M2: the nonlinear piece gamma_L Pi is about L* a0 / c^2 ~ 1e-9 where it matters, so the action's screen is linear
  and carries no mass scale; one universal L* is form B itself. Scale NOT forced. Dwarfs stay unscreened over most of
  the window (lambda below r_1/2) except perhaps the most compact dSph at the window top.
- M3: TRADES A CONSTANT (c_s about 1-2 km/s against the local baryons; dust gives 0). And the sign is wrong for the
  zinger: low-density systems (dwarfs, Pal 4) get the larger screen, the opposite of what keeps dwarfs on the law.
- M4: NUMEROLOGY (needs a pure number about 1e-9).
- M5: motion screen NOT IN THE ACTION and breaks dSphs (record); R_A = 0.03 AU breaks G1; PA4 opposite sense; R_3 far
  too large.
- Lane word guess: **NO MECHANISM**. The screen length is a coupling of the action (a stiffness or coherence length),
  and only physics below the action (a microphysical model of the clock medium) could fix it.

## 7. Files

`FROZEN_CRITERIA.md` (this, alone first), `lsm1_derive.py` (sympy + numbers, `.out`, `.json`), `lsm1_grade.py` (MUT1
graders, `.out`, `.json`), MUTATE outputs, `LSM1.lean` / `LSM1_MUTATE.lean` and logs in this folder,
`DEPARTURES.md`, `RESULT.md`.
