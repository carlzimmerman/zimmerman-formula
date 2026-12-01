# KYN1 RESULT: Neon's acceleration-keyed stiffness K(Q, Y). LOCAL ACCELERATION SELECTOR CLOSED, both footings

Criteria: CRITERIA.md, frozen and committed alone (7acb0516c1 on origin; local id 05abc5cf53, the criteria were cherry-picked onto origin/main; SHA-256 in CRITERIA_SHA256.txt) before any script or
number. No amendments. TEST lane (owner: "Yes, swing it"). kappa = 1/2 and 5.41 FITTED. Footings canonical
(a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled. Rule 6 stays ADOPTED. Adopts nothing. Cold dark energy is a
gravitating field component, never a particle. The claim is Neon's (an outside model); every step was re-derived.

## The words

| question | canonical | alt |
|---|---|---|
| Q1 convexity bound and saturation | **BOUND HOLDS** | **BOUND HOLDS** |
| Q2 Part B and the floors | **REPRODUCED, FLOOR CORRECTED** | **REPRODUCED, FLOOR CORRECTED** |
| Q3 dispersion | **DISPERSION AS CLAIMED** | **DISPERSION AS CLAIMED** |
| Q4 folds (spiral / KiDS early type / dwarf) | **FOLD FATAL** (FATAL / FATAL / SURVIVABLE (CANDIDATE)) | **FOLD FATAL** (same) |
| Q5 escape 1, forest-only stiffness | **FAILS BOTH** (growth and BBN) | **FAILS BOTH** |
| Q6 SPARC / KiDS | **SPARC LARGELY CAPTURED; KiDS CAPTURED** | **SPARC LARGELY CAPTURED; KiDS CAPTURED** |
| **Overall** | **LOCAL ACCELERATION SELECTOR CLOSED** | **LOCAL ACCELERATION SELECTOR CLOSED** |

Known answers KA1-KA5 pass. The twins TW1-TW3 bite. Lean: KYN1.lean exit 0 (12 theorems); KYN1_MUTATE.lean
2 errors, exit 1.

## What Neon got right, and the one thing missing

- **Right.**
  - The convexity bound (c^4/2) k0 <= a0^2 Phi_simple(u1) holds.
  - Part B holds.
  - Every per-system convexity floor reproduces to <= 0.07 %.
  - The dispersion relation is exact at leading WKB order.
  - The S-curve barrier holds.
- **Missing: the ghost line.**
  - The khronon's own gradient symbol is B = A - 1. Health needs 1 - A > 0 in both directions. PAPER68's J gives
    1 - A_par = 1/(1+x)^2 and 1 - A_perp = 1/(1+x).
  - If A crosses 1, the dispersion's denominator (1 - A) k^2 + M^2 vanishes at k^2 = M^2/(A - 1). The growth rate is
    then unbounded. With M = 0 the bracket A/(1-A) -> -infinity as A -> 1+.
  - Neon's saturator k_ext breaks this line. Its flux is constant, F = J'(g1), so A_perp = J'(g1)/g >= 1 for
    g <= g1 u1/(1+u1).
  - A healthy drop needs s = -h' < g - J'(g), where h = (c^4/2) k. Integrating gives Psi(u1) = u1 - ln(1+u1) >= Sigma^2/2.
  - Convex AND ghost-free together give the healthy floor Theta(u1) = u1 - ln(1+u1) - u1^2/(2(1+u1)^2) >= Sigma^2/2.
    Theta grows only linearly in u1, so the healthy floor is about Sigma^2/2, far above Neon's u1 ~ Sigma.

## Q1. BOUND HOLDS (both footings)

- The supporting line at g1 gives h0 <= g1 J'(g1) - J(g1) = a0^2 Phi_simple(u1) (sympy residual 0; Lean `phi_identity`,
  `supporting_line_bound`).
- The step k'(g1-) = 0 is derived, not assumed:
  - k >= 0 with k = 0 beyond g1 gives k'(g1-) <= 0;
  - convexity, H'(g1-) <= H'(g1+) = J'(g1), gives k'(g1-) >= 0.
- k_ext saturates the bound (KA3): h_ext(g1) = h_ext'(g1) = 0, H is linear on [0, g1], h_ext >= 0, and
  h_ext(0) = a0^2 Phi(u1).
- k_ext breaks the ghost line, as shown in the section above.

## Q2. Floors (|phi| = v_c^2, a lower bound on |phi| that favours Neon)

Every u1 below is a floor, in units of a0.

| system | footing | Sigma | Neon's claim | convexity floor (KYN1) | ghost-only floor | **healthy floor** |
|---|---|---|---|---|---|---|
| spiral, 150 km/s | canonical | 4.915 | 5.11 | 5.109 | 14.84 | **15.31** |
| spiral, 150 km/s | alt | 4.067 | 4.27 | 4.272 | 10.73 | **11.19** |
| KiDS early type, 250 km/s | canonical | 13.65 | 13.78 | 13.78 | 97.80 | **98.29** |
| KiDS early type, 250 km/s | alt | 11.30 | 11.44 | 11.44 | 68.05 | **68.55** |
| dwarf, 50 km/s | canonical | 0.546 | 0.748 | 0.748 | 0.650 | **0.909** |
| dwarf, 50 km/s | alt | 0.452 | 0.644 | 0.644 | 0.522 | **0.762** |

**BBN floor.** mu_K >= 8.890e6 / 8.889e6 Mpc^-1 (KD1; KA5 reproduces it as 8.8902e6 / 8.8867e6).

| system | footing | Neon's claim | convexity floor (KYN1) | healthy floor |
|---|---|---|---|---|
| spiral | canonical | 6.93e4 | 6.925e4 | **2.40e9** |
| spiral | alt | 5.73e4 | 5.730e4 | **1.64e9** |
| KiDS early type | canonical | not claimed | 1.92e5 | **1.85e10** |
| KiDS early type | alt | not claimed | 1.59e5 | **1.27e10** |

**r_max**, for a point mass (|phi| = g r), the same on both footings.

| case | Neon | KYN1 | reading |
|---|---|---|---|
| u >> 1 | 1.58 kpc | 1585 pc | REPRODUCED |
| u = 0.1 | 579 pc | **548.5 pc** | CORRECTED. Neon used the small-u asymptote sqrt(4u/3); exact Phi gives 548.5. Healthy floor: 529 pc |
| BBN floor | 0.11 pc | 0.1125 pc | CORRECTED by the frozen 2 % rule. Post hoc: this is rounding only |

- The healthy r_max shrinks as u grows: 956 pc at u = 1, 758 pc at u = 5, 531 pc at u = 13.78 and 218 pc at u = 100.
- **Part B holds, with one corrected step.**
  - The bound c^4 k0 >= M_bg^2 phi^2 to 0.01 % needs the FRW identity K'(q3) = 64 I0 (Lean `partB_identity`). It then
    gives K(Delta) >= M_bg^2 (Delta^2 - q3^2), with a relative error of 1.4e-8 for the dwarf.
  - Using the window's K'' alone, the dwarf misses 0.01 % (2.3e-4).
  - **Premise (stated, not in Neon).** The system's charge must sit above the window's lowest charge q(z = 3). For the
    minimal K, q(z = 3) = 3.2e-12, far below Delta = 2.5e-7 (spiral) and 2.8e-8 (dwarf).
  - The premise fails only if K is soft below the window: a mass under 2.27 Mpc^-1 there lifts q(z = 3) above a
    150 km/s Delta. Part B then gives no floor. That door is KR1 GC-T's: by density, the dust is captured at turnaround.
    KYN1 does not reopen it.

## Q3. DISPERSION AS CLAIMED (both footings)

- **Derivation (sympy).** The determinant of PAPER68's weak-field system was taken with K(Q, Y), stiffness treated as an
  enthalpy gamma rho_tau (gamma = 2 pi G L*^2). It gives exactly:

      omega^2 = 4 pi G rho_tau [(A k^2 - M^2)/((1 - A) k^2 + M^2) + L*^2 k^2/2]

  - The system is: rho_tau = -(1/4 pi G)[div(B grad Xi) + M^2 Xi], B = A - 1; Poisson with self-gravity;
    Xi = phi - sigma_dot; continuity with v = -grad sigma.
  - A is the total static symbol: A_par = H'' and A_perp = H'/g, with H = J - (c^4/2) K.
- **KA1.** With M = 0 and K_Y = 0, the relation gives PAPER68's M_theta - 1 = (1+x)^2 - 1 and x (Lean
  `paper68_limit_par`, `paper68_limit_perp`).
- **K_QY cross term.** It is -(1/8 pi G) div(gbar K_QY/c^2) dXi^2, a background-gradient shift of M^2 with no k
  dependence at leading WKB order.
- **Two refinements to Neon's wording.** Neither changes the formula.
  - When A < 0, the bracket lies in (-1, 0) (Lean `fold_bracket`). The rate is sqrt(4 pi G rho_tau |A|/(1+|A|)), so
    "-4 pi G rho_tau" is the bound, not the value.
  - For k << M the bracket is -1 whatever A is. That is the stiff sector's own Jeans collapse, which is KR1's capture.

## Q4. FOLD FATAL (both footings)

| system | fold window (ghost-free u1 below the convexity floor) | word | e-fold time | N (10 Gyr, full rate / \|A\| 0.01) | N (one passage) |
|---|---|---|---|---|---|
| spiral | EMPTY (needs >= 14.84 / 10.73, above 5.11 / 4.27) | **FOLD FATAL** | 14.6 Myr | 684 / 68 | - |
| KiDS early type | EMPTY (needs >= 97.8 / 68.1, above 13.8 / 11.4) | **FOLD FATAL** | 8.8 Myr | 1141 / 114 | - |
| dwarf | [0.650, 0.748) / [0.522, 0.644) | **FOLD SURVIVABLE (CANDIDATE)** | 43.8 Myr | 228 / 23 | 0.50 / 0.47 (line 1) |

The e-fold time and the 10 Gyr column are the same on both footings, because rho_tau = (1/2) M_bg^2 |phi| / (4 pi G).

- **Spiral and KiDS early type.** Below Neon's floor, every fold-tolerant K has A >= 1 somewhere (Lean `ghost_bracket`),
  so its growth rate is unbounded. In the same systems, every convex K up to the healthy floor is ghostly too.
- **Dwarf.**
  - The window is ghost-free. In spherical statics (F = g_N by Gauss), an A_par < 0 state is the middle root of
    F(g) = g_N, which is unstable. A stable static solution therefore jumps across the fold, and N is graded over one
    passage (t_dyn at the drop radius).
  - If the fold band were occupied for 10 Gyr, N would be 228 (23 at |A| = 0.01), far above the line.
  - PAPER68's precedent, N <= 0.048, is reported. It was not used as the line.
- **S-curve barrier: derived, and tighter than Neon's.** The steps are max F >= mean F = (J(g1) + h0)/g1 >= h0/g1
  (Lean `scurve_mean`). A point reaches the free branch from the captured one only where
  g_N g1 >= M_bg^2 phi^2/2 + J(g1):

  | system | footing | KYN1 barrier | Neon's form |
  |---|---|---|---|
  | spiral | canonical | g_N >= 4.27 a0 | 2.36 a0 |
  | spiral | alt | g_N >= 3.46 a0 | 1.94 a0 |
  | KiDS early type | canonical | g_N >= 12.8 a0 | 6.76 a0 |
  | KiDS early type | alt | g_N >= 10.5 a0 | 5.58 a0 |
  | dwarf | canonical | g_N >= 0.32 a0 | 0.20 a0 |
  | dwarf | alt | g_N >= 0.25 a0 | 0.16 a0 |

  All are evaluated at Neon's floor.

## Q5. Escape 1 (forest-only: M 53 Mpc^-1 on z 2-4.6, dropped above). FAILS BOTH (both footings)

- **Growth.** min M over z 3-1100 is 0 (53 on z 3-4.6), against the line of 630.957. FAIL.
- **BBN.** A quadratic K at 53 gives X = 1.89e9 (canonical) and 1.88e9 (alt), against the line of 0.067. FAIL.
  - A pole-type (DBI) high-z K would pass BBN, but not growth.
- **Capture.** KR1 GC-T: 53 > 26.85, so galaxies capture the dust anyway.

## Q6. SPARC LARGELY CAPTURED; KiDS CAPTURED (both footings)

SPARC has 175 galaxies and 3,391 points with Vobs > 0. A point is captured when g_obs < u1 a0.

| floor | footing | Sigma at Vflat | point-local Sigma (Vobs(R)^2) | galaxy mean | galaxies fully captured |
|---|---|---|---|---|---|
| Neon's convexity floor (most favourable) | canonical | 96.1 % | 89.4 % | 97.1 % | 145 / 175 |
| Neon's convexity floor | alt | 96.2 % | 90.0 % | 97.4 % | 146 / 175 |
| healthy floor | canonical | 99.5 % | 93.9 % | 99.0 % | 161 / 175 |
| healthy floor | alt | 99.4 % | 94.2 % | 99.1 % | 159 / 175 |

- **KiDS early types.** The stack's g_bar runs <= 5e-12 m/s^2. At its top, the law gives g_obs = 0.26 a0 (canonical)
  and 0.23 a0 (alt), against floors of 13.8 and 11.4.
  - The innermost radius for log M* 10.8 is 41.9 kpc, against r_max = 1.58 kpc.
  - All captured.

## Twins

| twin | what it does | result |
|---|---|---|
| TW1, Neon's non-variational M(Y) | Its linearisation has an odd first-derivative term 4 M M' phi phi' eta' with no eta'' partner, so it is not an Euler-Lagrange equation. Its flux is J'(g) alone: no floor, nothing captured | BITES |
| TW2, flipped convexity sign | Fails on k = 0 (0 >= 0.307 a0^2 is false) and in Lean (`flipped_bound`) | BITES |
| Wrong PAPER68 limit | Lean (`wrong_paper68_limit`) | fails, as it must |
| TW3, M_bg = 1.00 Mpc^-1 | Frees SPARC (0.09 % captured, both footings) but fails the forest line (1.00 < 53) | BITES |

## Disclosures and how this could be wrong

- **Script fix, not a criteria change.** The stiffness enthalpy sign in `kyn1_sym.py` was first written with the wrong
  sign: the first run gave -L*^2 k^2/2 and Q3 failed. It was fixed so that rho_tau > 0 is stabilised, as PAPER68 has it.
  That was the only change, and Q3 is a symbolic check, not a graded number.
- **The ghost line rests on PAPER68's weak-field structure.** That structure has the khronon density responding through
  B = A - 1 and the stiffness entering additively.
  - If the P-sector of the full constraint system changed how B enters, the floors would move.
  - The KA1 limit argues against that, but it is not a full Hamiltonian analysis.
- **Inputs that favour Neon.** |phi| = v_c^2 is a lower bound. MOND-regime potentials are deeper (logarithmic), which
  would raise every floor. The drop is to K = 0 exactly; any residual galactic stiffness makes things worse.
- **The point-mass r_max and the spherical S-curve argument are idealisations.** In a disc, the fold interface need not
  be sharp.
- **The e-fold estimate is an estimate.** rho_tau in the shell is taken as (1/2) M_bg^2 |phi| / (4 pi G), the static K
  density at mid-drop.
  - The dwarf's "survivable" word depends on the S-curve reading: one passage rather than 10 Gyr.
  - Two things would make it FATAL: a disc geometry that holds the fold band open, or an occupied band.
- **K is assumed convex in Q** (K_QQ > 0), as a cold sector needs. A g1 that depends on Q (non-separable K) is covered,
  because the floors are computed per Delta.
- **The KiDS word uses the top of the stack's g range.** In TW3, lower bins would be captured; this does not affect the
  main run, where every bin is captured.
- **Inputs not checked here.** The SPARC data are read as in QX8, PD1 and HZN2 (g_obs = Vobs^2/R; no inclination or
  distance errors propagated). KD1's BBN statistic is the record's own, not a fresh BBN likelihood. No LCDM parameter
  value enters a graded line.

## Files

| file | what it does |
|---|---|
| `kyn1_sym.py` -> kyn1_sym.json / .out | Q1, Q3, the ghost line, KA1, KA3, KA4, TW1, TW2, Part B, the barrier |
| `kyn1_num.py` -> kyn1_num.json / .out | Q2, Q4, Q5, Q6, KA2, KA5 |
| `kyn1_num.py --mutate` -> kyn1_num_MUTATE.json / .out | TW1-TW3 |
| KYN1.lean / KYN1_MUTATE.lean | Lean certificates |
| compile.txt / compile_MUTATE.txt | Lean compile logs |

Each run takes under 1 s on one thread.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
