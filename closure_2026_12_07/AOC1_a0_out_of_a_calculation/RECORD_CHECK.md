# AOC1 record check (read at local HEAD 8d0eeffded, path-limited reads only)

Lane question (owner, 2026-12-07): "find the ingredient that makes a0 come out of a calculation". An ingredient here is
ONE stated change to the adopted action (or one stated dynamical principle with an equation) under which
h = c H_Lambda / a0 (equivalently kappa) is the root of an equation, with every choice fixed before the number.

## K0: the law, read from the record (not from the brief)

- `closure_2026_11_19/UDP1_udg_population_host_field/udp1.py` line 63: `return 0.5 + np.sqrt(0.25 + 1.0 / y)`, i.e.
  nu(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N / a0; line 30: `A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}`.
- Equivalently g^2 / (a0 + g) = g_N, i.e. mu(u) = u / (1 + u), u = g / a0.
- The adopted action (RTS1 `FORM_B_RELATIVISTIC_THEORY.md` section 2): W(p) = (a0^2/K)[-p/a0 - ln(1 - p/a0)], K = 4 pi G;
  max_P [P.A - W(K|P|)] = (a0^2/K) j(u), j(u) = u - ln(1 + u), u = |A|/a0; a separate constant Lambda; stiffness
  F = b^2 f(Pi/b), b = rho_DE, gamma_L = K L*^2/2 (L* = 25 pc as run, FITTED); dust term mu_K = 1e9 per Mpc (P9).
- Static check by hand (to be re-done in sympy): static weak field, A = grad Phi, Lagrangian -(1/K)[g^2/2 - a0^2 j(g/a0)];
  its Euler-Lagrange equation is div[mu(g/a0) grad Phi] = 4 pi G rho with mu = 1 - j'(u)/u = u/(1 + u). MATCHES the law.
- **K0: MATCHES the brief. The run goes on.**

Measured kappa quoted in this lane (only these, read from the record): CFG493 0.417 +- 0.095 (STANDING.md line 282;
2 sigma band [0.227, 0.607]); MNRAS R1 0.450 +- 0.073 (STANDING.md line 281); Gaia DR4 Milky Way curve 0.580
(68 %: 0.4975 to 0.6775) canonical / 0.4825 (68 %: 0.4125 to 0.5600) alt (`closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/RESULT.md`).

## What each record lane already killed (one line each, read from its RESULT / output head)

| lane | what it killed |
|---|---|
| KDL1 (12-05) | seven routes inside the adopted action: C1 a0, Lambda, b additively separable, background blind; C2 every hyperbolicity / ghost condition homogeneous in a0; C3 static-slicing horizon regularity selects only a0 = 0, slicing identifications an HT menu; C4 scale group fixes nothing; C5 pi-weight conditional on premise A; C6 one-scale clock sector b = r a0^2/K gives 3.545 / 4.342; C7 clock wall free, natural point 5.789 |
| KAV1 (12-03) | the adopted action's clock sector carries zero vacuum energy at its minimum (W(0) = F(0) = 0); the action supplies no rule for Lambda |
| KVR1 (12-03) | 19 literature vacuum-energy rules (incl. sequestering R12: NO NUMBER; unimodular R13: integration constant); none gives 1/2, the definite ones give 1.447, 2.047, 2.894, 5.789 |
| KAP32 (11-30) | theorem T1: any rule linear in horizon quantities gives sqrt(8 pi/3) x rational x pi^n, never exactly 1/2; exactly 1/2 needs a rule quadratic in a0 with 1/(32 pi) |
| HZN1 / HZN2 (11-30) | ten published horizon / entropic / inertia mechanisms (Verlinde 0.482 / 0.583, covariant emergent gravity 0.507, Gibbons-Hawking 0.461, Milgrom 1999, McCulloch): none passes G1-G4; covariant EG has ghosts and gradient instability |
| KME1 / KPE1 | premise-mutation and 2562-premise grammars: every exact 1/2 is premise A relabelled or D-tuned |
| KLN1 (12-06) | the chain certified in Lean from one postulate (horizon distance = 2 vacuum lengths), proved equivalent to kappa = 1/2 |
| RSM1 (12-07) | the law as a constant Rindler span 2L: a restatement; the 1/2 is MOVED into the span |
| BEO1 (12-07) | occupation-number reading of nu: no content in the form alone; no word / no power on data |
| mass budget (`codex_mass_budget_2026_11_14/`) | crossing speed v* = a0/(10 q H): a consequence of a0, not a rule for it |
| `kappa_closure/` k01 (09-06) | zero-mode theorem: the background sees only Lambda + const x J(0); the Lambda-free repair gives a NEGATIVE vacuum energy, 220x too small |
| `kappa_closure/` k02 | a sequestering-type global constraint on the spacetime average of the MOND scalar's Lagrangian misses rho_Lambda by five orders today (universe averages ~0.01 a0, needs ~80 a0) and tends to zero in the de Sitter future |
| `kappa_closure/` k04 | four-form promotion a0 = beta sqrt(G)|q| with P(q) = Z q^2/2: a0 proportional to sqrt(G rho_Lambda) becomes structural but kappa is the free ratio Z/beta^2 = 7.96 |
| AEK1 (11-28) | Einstein-aether kinetic terms ADDED beside the law frame (not inside the law's function): about the law's switch-on, lane word EMPTY; no a0-Lambda equation |
| ARA1 inventory (12-03) | lists Zlosnik-Ferreira-Starkman 2007 (B9) and Blanchet-Marsat 2011 (B6) as published relativistic MOND forms; graded neither for a0-from-Lambda |

## The candidates and the nearest record lane

| id | ingredient | nearest record lane | why this differs (or: it does not) |
|---|---|---|---|
| T1 | law's function takes the khronon's full gradient invariant Y = A^2 - beta1 K_mn K^mn - beta2 K^2, no separate Lambda | k01 K3 (Lambda-free, background sees J(0) only), AEK1 (aether terms beside the law), KDL1 C3 | here the background sees J at y = -beta H^2/a0^2 != 0, so the law's own function sources the expansion; not in the record |
| T2 | a0 as a field: W's and b's scale follow the dark-energy field, a0(x) = kappa c sqrt(G rho_DE(phi)) | k04 (four-form a0), KDL1 C6; the record's tracking statement (a0(z) tracks rho_DE(z), memory note 10-06) is a relation between constants at each z, no field equation found in RTS1 or STANDING.md | a scalar field in place of a four-form; expected: the same free ratio |
| T3 | a0 a global variable varied in the action, Lambda = N a0^2 | k02 (global constraint on the MOND scalar's Lagrangian) | k02 used the older scalar kernel (nu_RAR, 2 - K_B); here the adopted j and a0 itself as the varied variable. Expected: DUPLICATE in class; number refreshed |
| T4 | dark energy = space-time average of the law's own sector over structure | k02 G2 (volume average of the scalar Lagrangian today) | same class; number refreshed with the adopted j. Expected: DUPLICATE |
| T5 (own) | Lambda selected by stationarity of the Euclidean on-shell action, including the law's sector on the static-patch foliation of S^4 | KDL1 C3 (static slicing, 3-volume integral, regularity) | C3 integrated J over a slice's proper 3-volume (divergent) and asked for regularity; T5 integrates over the Euclidean 4-volume (lapse-weighted, finite) and extremises over Lambda |
| T6 (own) | the stiffness scale b identified with Lambda / (8 pi G), and Lambda varied globally | KDL1 C6 (b tied to a0^2/K), k02 | the constraint comes from the stiffness F, not from W; ties Lambda to the screening sector |
| T7 (own) | the local version of T3: a0 a local field sigma with Lambda-term N sigma^2 and no kinetic term | k04 (environmental a0) | algebraic local equation instead of a flux; expected to break the static law |
| T8 (own) | Lambda as the one-loop vacuum energy of the clock / polarization fluctuations, cut off at the law's scale | KVR1 (Zel'dovich self-energy) | keeps Planck's constant: EXCLUDED by the lane's rule before any number |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
