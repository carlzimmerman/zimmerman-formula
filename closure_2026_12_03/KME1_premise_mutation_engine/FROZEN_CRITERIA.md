# KME1 FROZEN CRITERIA: a mutation engine on premise A

2026-12-03. Committed alone, before any engine script exists and before any mutant's kappa is computed in this lane.
kappa = 1/2 is FITTED and stays FITTED whatever this lane finds. Nothing is adopted. No dark-matter particle. Exact
algebra and Lean only; no data file, no network.

## 0. The question (owner, verbatim)

After being told that Lean proves the open premise is equivalent to kappa = 1/2: "bro can we create a mutation engine
on the premise to get closure?"

An engine cannot turn an equivalence into a derivation. Any statement that implies premise A implies kappa = 1/2, and a
relabelling of premise A adds nothing. This lane does the two things an engine can do rigorously:

- (I) certify independence: prove by machine that no relation in a stated library of standard physical relations, alone
  or together, fixes kappa;
- (II) search for a PARENT premise with surplus: a mutant of premise A that is internally consistent, gives exactly 1/2,
  is not a relabelling, and fixes something else that can be compared with a measured or adopted value.

"Closure" in this lane's result means only these two certified statements. Nothing is called derived.

Starting points (read, not repeated): `closure_2026_12_03/KFP1_kappa_half_formula_chain/` (premise A =
`VacuumSourcedPerSteradian`; T6_premise_iff_half), `closure_2026_12_03/KVR1_vacuum_energy_rules/` (19 literature rules,
kappa = beta / sqrt(A)), `closure_2026_12_03/KAV1_action_vacuum_energy/` (a0 is a free constant of the adopted action),
`closure_2026_11_30/KPE1_kappa_premise_engine/` (the earlier premise engine over couplings and dimension; register row
K848), `closure_2026_11_20/NED2_second_law_mutation_search/` (the earlier mutation-engine layout), the CFG894 campaign
rules, register (848 rows, last K848) and `kappa_campaign_lee.out`.

## 1. Common form of every mutant

Every mutant is one physical statement of the form "there is a length L defined by CONDITION applied to SOURCE counted
with COUPLING and ANGULAR COUNT on a region of SHAPE in D space dimensions, and a0 is the ACCELERATION READING at L".
Each condition reduces, before any identification, to

    X G rho_F L^2 = c^2,      X = m x s x Q

and each acceleration reading to a0 = f c^2 / L. Hence, exactly,

    kappa = a0 / (c sqrt(G rho_F)) = f sqrt(X) = f sqrt(m s Q).

rho_F is the footing density: canonical rho_F = rho_DE (w = -1); alt rho_F = rho_total = rho_DE + rho_m (w_m = 0), with
Omega_L = rho_DE / rho_total kept SYMBOLIC and evaluated at 0.6847 only at the end. The two footings are computed
separately and never pooled. Premise A is S1, C1, O1, H1 (cone), L1, F1, D = 3: X = 1, f = 1/2, kappa = 1/2.

## 2. The axes and every option (fixed here; nothing is added after the engine runs)

Omega_{D-1} = full solid angle in D space dimensions: 2 (D = 1), 2 pi (D = 2), 4 pi (D = 3).

### Axis S, the source (s = source density / footing density)

| id | source | picture | s canonical | s alt (Omega_L symbolic) |
|---|---|---|---|---|
| S1 | density rho | Newtonian mass | 1 | 1 |
| S2 | absolute active mass abs(rho + 3p/c^2) | GR Newtonian limit (Tolman / Whittaker), magnitude | 2 | abs(1 - 3 Omega_L) = 3 Omega_L - 1 |
| S3 | inertial mass rho + p/c^2 | Euler equation / enthalpy | 0 | 1 - Omega_L |
| S4 | absolute trace abs(rho - 3p/c^2) | Ricci-scalar source, R = 8 pi G T / c^4 | 4 | 1 + 3 Omega_L |
| S5 | signed active mass rho + 3p/c^2 | GR acceleration equation, sign kept | -2 (repulsive) | 1 - 3 Omega_L |

### Axis C, the coupling (as it appears in the corresponding standard equation)

| id | coupling | equation | Q it gives |
|---|---|---|---|
| C1 | G | Newton's force law, angular count explicit | O value x geometric factor of the shape |
| C2 | Omega_{D-1} G | Gauss / Poisson in D dimensions (4 pi G at D = 3) | Omega_{D-1} x geometric factor |
| C3 | 8 pi G | Einstein equation, curvature scale (D = 3) | 8 pi |
| C4 | 8 pi G / 3 | Friedmann rate (D = 3) | 8 pi / 3 |
| C5 | 4 pi G / 3 | acceleration (Raychaudhuri) equation of a ball (D = 3) | 4 pi / 3 |

Geometric factor of the shape (field at the edge of a uniform region of size L, force-law normalisation): cone 1,
ball 1/D, cylinder 1/2, slab 1.

### Axis O, the angular count

| id | count | value |
|---|---|---|
| O1 | one unit of solid angle (1 sr at D = 3, 1 rad at D = 2, one direction at D = 1) | 1 |
| O2 | the two directions of one dimension | 2 |
| O3 | pi of solid angle | pi |
| O4 | 2 pi (hemisphere at D = 3, full circle at D = 2) | 2 pi |
| O5 | 4 pi / 3 (the unit ball's volume) | 4 pi / 3 |
| O6 | 4 pi (full sky at D = 3) | 4 pi |
| O7 | implicit (the count is already inside the coupling) | 1 |

### Axis H, the shape of the region

H1 cone (apex at the point where the field is read), H2 ball, H3 cylinder (radius L), H4 slab (half-thickness L).

### Axis L, the condition that defines the length (m factor)

| id | condition | m | where it is defined |
|---|---|---|---|
| L1 | field at the edge (cone: at the apex) equals c^2 / L | 1 | every shape |
| L2a | potential depth at the edge, from infinity, equals c^2 / 2 (G M / L = c^2 / 2) | 2 | ball, D = 3 |
| L2b | potential depth at the centre (cone: apex), from infinity, equals c^2 / 2 | 3 ball (3 G M / 2L); 1 cone (Omega G rho L^2 / 2) | ball or cone, D = 3 |
| L3 | escape speed from the centre (cone: apex) equals c | as L2b (v^2 = 2 Phi) | ball or cone, D = 3 |
| L4a | light-crossing time L / c equals the harmonic fall time from the edge to the centre in the region's linear field, pi / (2 sqrt(Q G s rho)) | 4 / pi^2 | ball, cylinder, slab |
| L4b | light-crossing time equals the homogeneous collapse time sqrt(3 pi / (32 G s rho)) | 8 / pi^2 (with Q = 4 pi / 3) | ball, D = 3 |
| L5 | the region is the Schwarzschild horizon of its own mass, L = 2 G M / c^2 | 2 | ball, D = 3 |
| L6 | rate / curvature length, L = c / sqrt(Q G s rho) | 1 | couplings C3, C4, C5 only; ball, D = 3 |

### Axis F, the acceleration reading (a0 = f c^2 / L)

| id | reading | f |
|---|---|---|
| F1 | Newtonian uniform acceleration from rest to c over L | 1/2 |
| F2 | surface gravity of a Schwarzschild horizon of radius L | 1/2 |
| F3 | surface gravity of a de Sitter horizon of radius L (c H) | 1 |
| F4 | Rindler: the observer whose horizon lies at distance L | 1 |
| F5 | special-relativistic uniform proper acceleration from rest to v = c over L | none (no finite a) |
| F6 | special-relativistic proper acceleration from rest to proper speed gamma v = c over L (gamma = sqrt 2) | sqrt 2 - 1 |
| F7 | thermal: Unruh temperature of a0 equals the Hawking temperature of a Schwarzschild horizon of radius L | 1/2 |
| F8 | thermal: Unruh temperature of a0 equals the Gibbons-Hawking temperature of a de Sitter horizon of radius L | 1 |
| F9 | circular orbit at speed c at radius L | 1 |

### Axis D, the number of space dimensions: 1, 2, 3.

Grammar size: 5 x 5 x 7 x 4 x 8 x 9 x 3 = 151,200 mutants per footing.

## 3. The CONSISTENCY rule (fixed in advance)

A mutant is CONSISTENT only if every clause below holds; otherwise it mixes incompatible pictures and is INCONSISTENT
(its kappa is still computed and listed, never graded).

1. Source. S3 (inertial mass) sources no field and no length in any of these conditions: always inconsistent (and on
   the canonical footing s = 0 gives no finite L). S4 (trace) only with C3 and L6. S5 (signed) only with C5 and L6
   (de Sitter acceleration, where the sign makes the rate real); elsewhere a field condition needs the magnitude, S2.
   S2 not with C3 (8 pi G already holds the 2 of R_00 = 4 pi G (rho + 3p)) and not with C4 (Friedmann sources rho
   only).
2. Coupling and count. C1 needs an explicit count: on a cone, O in {O1, O3, O4, O6} with O <= Omega_{D-1}, and O2 only
   at D = 1 (two directions are a set of measure zero for D >= 2); O5 is a volume, not a solid angle, and O7 has no
   count: both inconsistent with C1 on a cone. On a ball, cylinder or slab, C1 needs O = Omega_{D-1} exactly (O2 at
   D = 1, O4 at D = 2, O6 at D = 3): a mass counted over one shape and a field over another is the forbidden mix.
   C2 to C5 already contain their count: O7 only.
3. Coupling and shape. C1 any shape. C2 not on a cone (Gauss's law needs a closed symmetric region). C3, C4, C5 ball
   only, D = 3 only.
4. Shape and dimension. Cylinder only at D = 3. Ball, slab and cone at every D.
5. Condition. L1 every shape. L2a, L4b, L5 ball D = 3 only. L2b, L3 ball or cone, D = 3 only. L4a ball, cylinder, slab
   (no linear field inside a cone). L6 only with C3, C4 or C5 (it needs a rate or curvature equation); C3 and C4 only
   with L6 (they define no field at an edge).
6. Reading. F1, F4, F6, F9 are kinematic statements about a length: consistent with any consistent length. F5 is
   always inconsistent (no finite acceleration takes a body to c). F2 and F7 need a Schwarzschild horizon: L5 only.
   F3 and F8 need a de Sitter horizon: L6 with (C4, S1) or (C5, S2 or S5) only (the de Sitter Hubble radius).
7. The alt footing uses the same clauses; S3 is inconsistent there too.

## 4. Classes for every mutant

- kappa: closed form f sqrt(m s Q), exact (sympy, symbolic pi, symbolic Omega_L), both footings; EXACT HALF if
  kappa = 1/2 identically (sympy `simplify(kappa - 1/2) == 0`, Omega_L symbolic, so an alt hit must hold for every
  Omega_L).
- TRIVIAL-A: the mutant's equation is premise A's equation (X = 1 and f = 1/2): a relabelling of premise A. Proved in
  Lean (section 7).
- TRIVIAL-K: X f^2 = 1/4 with (X, f) not equal to (1, 1/2): a different reading that is still one equation in a0 and
  hence equivalent to kappa = 1/2 alone. Called NEW only for the record of how it got there; it is a restatement
  unless it has surplus (section 5).
- Duplicates: a mutant's kappa value (canonical footing) is compared with every determinate kappa in
  `kappa_attempts_register.csv` (column kappa) and with KVR1's closed forms; |difference| < 5e-4 is a VALUE DUPLICATE,
  and the matching row ids are listed.

## 5. Surplus targets (values and errors fixed here)

For every consistent exact-1/2 mutant the engine asks what else the same premise, applied consistently, fixes:

| id | target | value, error | status | kind a mutant needs to reach it |
|---|---|---|---|---|
| T1 | cold-component share | 5.41 +- 0.10 (fitted to the CMB; the Planck 2018 Omega_c / Omega_b = 5.36 +- 0.07, quoted from memory, PROVISIONAL) | FITTED | a ratio of a cold-component density to the baryon density |
| T2 | rule 6 caustic index | k = 3 exactly | ADOPTED | a count of caustics or orbits |
| T3 | blend scale | b / rho_DE = 1 exactly | ADOPTED | the density the a0 law switches at, got out of the premise (not put in as the footing) |
| T4 | dark-energy fraction | Omega_L = 0.6847 +- 0.0073 (provisional, from memory) | MEASURED | the Omega_L at which the premise applied to the vacuum alone and to the total density gives the same a0 (footing coherence: s_can(S) Omega_L = s_alt(S, Omega_L)) |
| T5 | time dependence of a0 | a0 proportional to sqrt(rho_DE(z)) | the law's own design | a source other than rho_DE would change it |
| T6 | the cosmological constant | Lambda = 32 pi a0^2 / c^4 at kappa = 1/2 | KFP1 E2 (identity) | a number not already implied by kappa = 1/2 |
| T7 | the second footing | kappa_alt measured 0.465 +- 0.076 (and CFG493 0.345 +- 0.078) | MEASURED | the same premise must give one a0 on both footings |

Rules for a reproduction: a target counts as REPRODUCED only if the mutant contains a quantity of the stated kind AND
its value lies within the stated error (exact targets: exactly). A numerical coincidence between a number of another
kind (for example D = 3 and k = 3, or X = 1 and b / rho_DE = 1) is listed as NUMEROLOGY and never counts. T6 is an
identity of kappa = 1/2 and never counts. A target that the grammar has no axis for is NOT REACHABLE.

Mechanical numbers (also listed for every exact-1/2 mutant and used by the chance null, section 6): X, 1/X, f,
L H_L / c = sqrt(8 pi / (3 X)), compared with the windows 5.41 +- 0.10, 3 +- 0, 1 +- 0, 0.6847 +- 0.0146 (2 sigma).

## 6. Chance (the campaign's look-elsewhere method)

- Decoy ranks (as KPE1): exact landings of consistent canonical mutants on 1/4, 1/3, 1/2, 2/3, 3/4, 1, 3/2, 2; the
  rank of 1/2 among them.
- Shuffle null: the numeric option values of the factor slots (s canonical for S1-S5, the counts O1-O7, the coupling
  values of C3-C5, the geometric factors of the four shapes, the m values of L1-L6, the f values of F1-F9) are pooled
  and randomly reassigned across slots (a permutation, seed 20261203, 20,000 draws); the consistency structure is kept.
  For each draw the engine counts consistent canonical mutants with kappa exactly 1/2 (E_exact) and joint landings
  (exactly 1/2 AND at least one mechanical number of section 5 inside its window; E_joint). Exactness in the null is
  exact rational-and-pi arithmetic.
- Level fixed here: a joint landing is significant only if the null's P(E_joint >= observed) <= 0.0027 (3 sigma).
  Since the campaign's prior P_LEE(exact, simple) is 0.2090, exact landings alone are never significant.

## 7. Lean

Run exactly as KFP1 does, from `fable_independent_2026/lean_2026` with `lake env lean <file>`, no shared project file
changed (lean-toolchain leanprover/lean4:v4.34.0-rc2; the Mathlib in lake-manifest.json). KFP1's definitions are
restated word for word in namespace KME1 (KFP1's file is not importable as a module).

- (a) a general theorem: any mutant "X G rho L^2 = c^2 and a = f c^2 / L" gives kappa = f sqrt(X); for every surviving
  exact-1/2 mutant, a theorem that it is equivalent to `VacuumSourcedPerSteradian` (TRIVIAL-A) or implies kappa = 1/2
  (TRIVIAL-K).
- (b) INDEPENDENCE: the library of standard relations (Friedmann rate, Lambda = 8 pi G rho / c^2, de Sitter radius and
  surface gravity, Poisson field of a uniform ball, Schwarzschild radius of the ball's mass, homogeneous free-fall time,
  the w = -1 acceleration equation, Unruh and Gibbons-Hawking temperatures with hbar and k_B, the light-crossing time
  of the de Sitter radius) is encoded as hypotheses; theorem: for EVERY kappa > 0 and every c, G, rho > 0 there is an
  assignment of all the library's quantities satisfying every relation with a0 = kappa c sqrt(G rho). A second theorem:
  two different kappas satisfy the same library with the same values of every library quantity. Corollary: no
  relation of the library, alone or together, fixes kappa.
- No `sorry`, no added `axiom`; `#print axioms` for every theorem.
- Mutated twin KME1_MUTATE.lean: (i) the independence theorem with premise A added to the library (must fail: premise A
  fixes kappa), (ii) a TRIVIAL-A equivalence with the angular count changed to 4 pi (must fail). It must not compile.
- Engine twin: `kme1.py --mutate` changes F1's f from 1/2 to 1; premise A must leave the exact-1/2 set; the checks must
  report the change (exit 1 by design).

## 8. Known-answer checks (must pass before any word is given)

KA1 premise A gives kappa = 1/2. KA2 S1 C4 L6 F3 gives sqrt(8 pi / 3) = 2.894 (KVR1 R06). KA3 S1 C1 ball D=3 L5 F2
gives sqrt(2 pi / 3) = 1.447 (KVR1 R01). KA4 S1 C1 O6 cone L1 F1 gives sqrt(pi) (KFP1 C3). KA5 S2 C1 ball L5 F2 gives
sqrt(4 pi / 3) = 2.047 (KVR1 R19). KA6 L2b and L3 give identical kappa for every mutant (relabelling). KA7 L4b with S1
gives X = 32 / (3 pi) (KFP1 R4). KA8 no kappa depends on G, c or rho.

## 9. Pre-declared words

- **PARENT PREMISE WITH SURPLUS FOUND (CANDIDATE, TO BE AUDITED)** only if a consistent, non-trivial mutant gives
  exactly 1/2 AND reproduces at least one target of section 5 within its error (kind-matched) AND the joint landing
  beats the chance null at P <= 0.0027.
- **ONLY RESTATEMENTS** if every exact-1/2 mutant is trivial, inconsistent or without surplus.
- **NO EXACT MUTANT** if no consistent mutant gives exactly 1/2 (would contradict KA1; then the engine is wrong).
- Separately: **INDEPENDENCE CERTIFIED** if Lean theorem (b) compiles with no `sorry` and only the standard axioms
  (propext, Classical.choice, Quot.sound), and the twin fails.
- A candidate is never called a derivation in this lane.

## 10. Outputs

`kme1.py` -> `kme1.out`, `kme1.json`, `kme1_mutants.csv` (every mutant: axes, consistency, kappa canonical and alt
closed forms and values, class, duplicates); `kme1.py --mutate` -> `kme1_MUTATE.out`; `KME1.lean`, `KME1_MUTATE.lean`,
`lean_run.txt`; `RESULT.md`; `PROPOSED_REGISTER_ROWS.csv` in the register's layout (the register and every campaign file
are not edited). Scripts run with `python3 -I -B`, at `nice -n 17`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
