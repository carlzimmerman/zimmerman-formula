# MCM1 RESULT — can one microscopic clock medium fix both kappa and L*? (the "locked pair" test)

Lane MCM1, 2026-12-10. Carl's decision (2026-12-10): keep pushing on the honest gaps.
- Criteria: `FROZEN_CRITERIA.md`, committed alone first (origin da4812ceb9).
- Departures: D1-D5 in `DEPARTURES.md`. None changes a word.
- Information only. Adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED.
- Footings are never pooled.
- Cold dark energy is a gravitating field component. C4 is the quarantined Path A reading ("dark medium"); its numbers
  are not the framework's.
- DRV1's files are not edited.

## Word: **NO COMPRESSION / NO COMPRESSION** (canonical / alt)

In plain words:
- Five kinds of microscopic medium were built, each with its long-wavelength limit matched to action (A)'s clock sector
  in sympy.
- None fixes kappa and L* with fewer inputs than the two constants it would replace.
- In every medium, kappa and L* come from different parts of the microphysics:
  - kappa is a pure number set by how the law couples to matter;
  - L* needs a separate microscopic scale (a mass, a sound speed, a vev or a lattice spacing).
- One input therefore cannot fix both.
- Every member that has no free input left misses the L* window by 7 to 24 decades:
  - above it (Hubble-scale lengths, about a Gpc);
  - or below it (micrometres to millimetres).

## Why, in three steps (`mcm1_derive.py` -> `mcm1_derive.out` / `.json`; every check PASS)

1. **Without hbar there is only one length.** {G, c, rho_DE} make a single length, L_H = c / sqrt(G rho_DE): 1.556e10 pc
   canonical, 1.287e10 pc alt (sympy, unique exponents).
   - With a0 = kappa c sqrt(G rho_DE), every classical length is L_H x kappa^n x a number. Examples:
     c^2/a0 = L_H/kappa and a0/(G rho_DE) = kappa L_H.
   - 25 pc is 1.61e-9 / 1.94e-9 L_H.
   - With kappa in [0.30, 0.70], a pure power would need n = 17 to 57. The frozen reach (n <= 4, prefactor >=
     1/(4 pi)^2) bottoms at 5.1e-5 (Lean `classical_cannot_reach`).
   - So a medium that locks kappa and L* classically puts L* near a Gpc.
2. **With hbar, exactly one dimensionless group appears:** N = hbar G^2 rho_DE / c^5 = rho_DE / rho_Planck (sympy
   nullspace).
   - Any forced L* is then L_H times a power of N.
   - Otherwise it needs a new micro scale, which is an input.
3. **kappa and L* sit in separate sectors.** In the one class that produces the law (C4), kappa = sqrt(8 pi) alpha^3
   and xi = 2 Lambda m^2 / rho.
   - sympy: d kappa / dm = 0 and d xi / d alpha = 0.
   - The map from (alpha, m) to (kappa, xi) is diagonal, so there is no lock.
   - C1 (Gross-Pitaevskii) and C3 (Mexican hat) do not produce the law at all. The law's 1/r branch needs
     P(X) ~ X^(3/2): for P ~ X^p the field falls as r^(-2/(2p-1)), so p = 3/2 (sympy). GP has p = 2 and gives r^(-2/3).

## Classes

| id | micro medium (matching, sympy) | free inputs | outputs fixed in-window | forced members (both footings) | word |
|---|---|---|---|---|---|
| C0 | any hbar-free medium | 0 | 0 | c^2/a0 3.11e10 / 2.58e10 pc; c/sqrt(G rho_DE) 1.56e10 / 1.29e10 pc; a0/(G rho_DE) 7.8e9 / 6.4e9 pc; wall-network lock (a0 = 2 pi G sigma/c^2, sigma = rho_DE c^2 b) b = kappa L_H/(2 pi) = 1.24e9 / 1.02e9 pc | **LOCKS-BREAKS**: the screen swallows the law (LSM1 M1c) |
| C1 | GP condensate clock. Bogoliubov omega^2 = c_s^2 k^2 (1 + hbar^2 k^2 / 4 m^2 c_s^2) and static response 1 + hbar^2 k^2 / 2 m^2 c_s^2 matched to (A)'s K k^2 (1 + L*^2 k^2 / 2): L* = hbar/(m c_s) (static) or hbar/(sqrt2 m c_s) (dynamic) | 1 (the product m c_s) | 0 | none forced. As a quantum Jeans length at the cosmic cold mean, 25 pc needs m = 1.44e-15 eV (window 1.2e-17 to 1.9e-15 / 1.7e-15 eV); hbar/(m L*) = 5.3 cm/s | **TRADES** (L* for m c_s) and **NO LAW** (kappa stays fitted beside it) |
| C2 | elastic aether: a stiffness d (div a)^2 beside c4 a^2, so L*^2 = 2 d / c4; or a lattice / domain-wall network of spacing b | 1 (d or b) | 0 | C2a needs the coupling (L*/(c^2/a0))^2 = 6.5e-19 / 9.4e-19 (unforced); C2b L* = b; the lock is in C0's row | **TRADES**; the lock **LOCKS-BREAKS** |
| C3 | relativistic Ginzburg-Landau clock, V = lambda (|Phi|^2 - v^2)^2, with condensation energy lambda v^4 = rho_DE c^2. Canonical gradients give m_r = 2 sqrt(lambda) v and L* = hbar/(m_r c) = v/(2 Lambda^2) | 1 (v, or lambda) | 0 | C3a v = M_Pl: L* = L_H/(2 sqrt(8 pi)) = 1.55e9 / 1.28e9 pc. C3b v = Lambda (lambda = 1): L* = 4.4e-5 / 4.0e-5 m. C3c grammar v = Lambda^(1-s) M_Pl^s: 25 pc needs s = 0.7406 / 0.7429 (lambda = 1.1e-89 / 7.3e-90) | **LOCKS-BREAKS** (C3a: law swallowed; C3b: G6 and G1); grammar **NUMEROLOGY** |
| C4 | Path A (quarantined) P(X) superfluid: c_s^2 = rho^2 / (4 Lambda^2 m^6), xi = hbar/(m c_s) = 2 Lambda m^2 / rho, kappa = sqrt(8 pi) alpha^3 | 2 (alpha, m) | 0 | C4a at PA4's forced m (0.2076 / 0.2172 eV, fixed by QX28's K_min): xi = 1.6e-6 m (solar-neighbourhood density), 1.3e-5 m (MW point), 3.8e-2 m (Pal 4 environment), 4.0 m (cosmic cold mean): 17 to 24 dex below 25 pc, and longer where the density is lower. C4b alpha = 1: kappa = sqrt(8 pi) = 5.01 | **TRADES** (kappa for alpha, one for one) and **LOCKS-BREAKS** (xi; G6 and G1) |

**The closest miss (C3c).**
- The vev v = (Lambda M_Pl^3)^(1/4) (s = 3/4) gives L* = 48.1 pc canonical and 40.7 pc alt. That is inside the window
  and under the dwarfs' ~105 pc top. s = 7/9 gives 328 / 277 pc.
- It does not count, for three reasons:
  - **It is expected by chance.** 45 fractions p/q with q <= 12 lie in (0, 1). The window is 0.056 wide in s, so
    2.5 landings are expected and P(>= 1) = 0.92. The "lengths" form l_DE^(1-w) L_H^w lands too (5/7, 8/11, 3/4;
    2.5 expected; D4).
  - **No symmetry or quantisation gives 3/4.**
  - **C3 has no law.** So even a forced s would replace L* by a pure number and leave kappa fitted. That would cut one
    constant, not lock the pair.
- The quartic coupling it implies, lambda ~ 1e-89, is itself the unexplained small number.

**Predicted against fitted.** No class predicts kappa. The one that produces the law (C4) only trades it: kappa = 1/2
needs alpha = 0.4637. Its gravitational-strength member gives 5.01 against the window [0.30, 0.70].

| member | predicted L* | fitted L* |
|---|---|---|
| C3a | 1.55e9 pc | 25 pc |
| C3b | 4.4e-5 m | 25 pc |
| C4a | micrometres to metres | 25 pc |
| C0 / C2 lock | ~1.2e9 pc | 25 pc |

## Consequences graded

- **G8 / c_T.** For a TT wave the aether's acceleration a^i = Gamma^i_00 = 0 at linear order (sympy). The stiffness
  (div a)^2 and the c4 a^2 term therefore do not touch c_T. c_T^2 = 1/(1 - c13) still needs c13 = 0, a separate
  choice. **PASS conditional** on c13 = 0.
- **BBN bound on mu_K (LSM1 M1).** Not triggered. In C1, C3 and C4 the clock is a Goldstone phase and stays massless.
  - C3's amplitude mode is a new scalar of mass hbar/(c L*) = 2.6e-25 eV at L* = 25 pc.
  - That mode is not the khronon. The record holds no bound on it, so it is flagged, not graded.
- **CMB S13d and the forest.** C1a's condensate sound speed, about 5 cm/s, sits 5 dex below the forest bound
  (6-13 km/s). w = c_s^2 = 0 at linear order holds to that accuracy: no break. C4's medium is condensed with
  c_s ~ rho; PA2 / QX28's gates were not re-graded here.
- **Density sign / dSphs (LSM1 M3).** Every density-dependent member has the wrong sign: the lower the density, the
  longer the screen.
  - C1 environment reading (D3), calibrated to 25 pc at the Sun: Pal 4's environment 313 pc (above LMAX, so G12 / G16
    NOT GRADED, as in LSM1 M3env); the cosmic mean 1,000 pc.
  - C4: xi ~ 1/rho.
- **Cassini / G1 and G6.** Read through the window, with the [1/2, 2] matching band carried.
  - C3b and C4a fall below 21.8 / 22.9 pc: G6 FAILS, and G1 is cited from LSM1 M5b.
  - C0, C3a and the C2 lock fall above ~5 kpc: the law is swallowed (LSM1 M1c).
- **Path A quarantine.** C4's numbers stay in this section, labelled, and are not quoted as the framework's.

**Bonus: X = 5.41.** In C1, C3 and C4 the share is a conserved U(1) charge, the medium's net asymmetry, so it is an
initial condition. Nothing here derives it, which is consistent with Carl's decision (2026-12-10) to read it as
free. CHQ1's charge quantum renamed it the same way.

## Controls and MUTATE

- **Controls (all PASS):**
  - K0: kappa = 1/2 with the footing densities gives the record's a0, 9.36026e-11 / 1.13120e-10.
  - K1: PA4's Lambda_s = 2.2401 / 2.4626 meV and alpha^3 = 0.099736.
  - K2: LSM1 M4's 25 pc / (c^2/a0) = 8.03e-10.
- **MUTATE (a)** (`mcm1_derive_MUTATE.out`): a planted forced vev at s = 0.7406 with a forced kappa = 1/2 reads
  **LOCKED PAIR**. The test can see a lock.
- **MUTATE (b):** a planted pure number in the C2 lock.
  - As frozen (1e-9), it lands at 1.2 / 1.0 pc and reads below the window. That frozen number was a slip (D2).
  - At 2e-8 it lands at 24.8 / 20.5 pc and reads LOCKS-PASSES.

## Lean

`fable_independent_2026/lean_2026/MCM1.lean`, 12 theorems: `no_class_compresses`, `classical_cannot_reach`,
`c1_static_match`, `c1_dynamic_match`, `c3_coherence`, `c4_healing`, `c4b_kappa_out`, `c3a_above`, `c2b_lock_above`,
`c3b_below`, `c4a_below`, `grammar_hits`.

- `lake env lean MCM1.lean`: exit 0 (50 s, 5.8 GB RSS).
- `#print axioms`: 11 / 12 theorems use [propext, Classical.choice, Quot.sound]; `no_class_compresses` (by `decide`)
  uses none.
- 0 sorry.
- Twin `MCM1_MUTATE.lean`: exit 1. All four mutants fail:
  - a planted compressing class;
  - C3b inside the window;
  - alpha = 1 giving kappa in the window;
  - 5/7 in the vev window.

## Against the by-hand guess

- **Right:**
  - every class word and the lane word;
  - C0's Gpc lock;
  - C1's trade and NO LAW;
  - C2a's ~1e-18 coupling and the c_T reading;
  - C3a ~ Hubble and C3b ~ 0.1 mm (4e-5 m);
  - C4's micrometre-to-metre healing lengths and kappa = 5.01;
  - X as an initial condition.
- **Off:**
  - The C3c landings are 3/4 and 7/9 in the frozen vev form. My 5/7 was in the lengths form, where 5/7, 8/11 and 3/4
    all land.
  - The expected count is 2.5, not "about one".
  - C1's mass comes out ultralight (1e-15 eV), which I had not estimated.

## Proven / assumed / not claimed

- **Proven** (sympy for the matching, Lean for the counting and inequalities):
  - an hbar-free medium has one length, and kappa in its window cannot bring it to the L* window;
  - with hbar, there is exactly one dimensionless group;
  - Bogoliubov and the static response give L* proportional to hbar/(m c_s);
  - the Mexican hat gives L* = v/(2 Lambda^2);
  - the P(X) healing length is 2 Lambda m^2 / rho, and its kappa is independent of m;
  - only P ~ X^(3/2) gives the 1/r law;
  - a TT wave carries no aether acceleration at linear order;
  - every forced member lands outside the window.
- **Assumed:**
  - the identification of action (A)'s L*^2 = 2 gamma_L / K with each medium's k^4/k^2 coefficient, with the
    [1/2, 2] band for convention factors;
  - "single scale" means the medium's energy density is rho_DE;
  - "gravitational strength" means v = M_Pl or alpha = 1;
  - the gate proxies read through HFX1's window and LSM1's rows, not re-run.
- **Not claimed:**
  - that no microscopic medium could lock the pair;
  - These five classes (13 forced members plus one grammar) close. A lock would need one micro input to enter both the
    law's coupling and the coherence length, and none of these media does that.
  - Any change to a gate word, to the spine (P6, P11, P14 and S17 stay POSTULATE-FITTED), or to the windows.

## Files

- Lane files: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`.
- Derivations: `mcm1_derive.py` -> `mcm1_derive.out` / `.json`; MUTATE `mcm1_derive_MUTATE.out` / `.json`.
- Lean logs: `mcm1_lean.out`, `mcm1_axioms.out`, `mcm1_mutate_lean.out`.
- Lean sources: `fable_independent_2026/lean_2026/MCM1.lean`, `MCM1_MUTATE.lean` (run with `lake env lean`; no
  lakefile edit).
- No spine patch is proposed.
