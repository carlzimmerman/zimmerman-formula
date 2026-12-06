# KDL1 LEDGER: every hypothesis tested, killed ones included

> kappa = 1/2 is FITTED and stays FITTED in the record until the owner decides otherwise. 5.41 FITTED. Footings never
> pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.

Criteria: `FROZEN_CRITERIA.md` (691232003d). Notation: I1 = a0^2 / Lambda = kappa^2 / (8 pi); kappa = 1/2 <=> I1 = 1/(32 pi).
Each entry: statement (frozen or written before its algebra), script, result, attacks, decoy test, status, ledger rows.

---

## C1 VAR: variational / constraint coupling (frozen 691232003d; worked 2026-12-05)

**Starting assumption.** The Euler-Lagrange equations of the full action in (g, tau, P, lambda), its Bianchi identity and
its constraint chain hold every relation the action imposes among its constants.

**Script.** `scripts/verify_c1_var.py` -> `scripts/verify_c1_var.out`; `--mutate` -> `scripts/verify_c1_var_MUTATE.out`.

**Derivation, step by step.**
1. The Lagrangian density at fixed fields is a sum of terms each carrying one constant: Lambda only in -2 Lambda/(4K),
   a0 only in W, b only in F, mu_K only in the dust term. Every mixed second derivative with respect to two constants
   vanishes identically (lines a). So the field equations are additively separable in the constants; any relation
   between two constants would have to come from an integrability condition of the system, not from one equation.
2. On de Sitter (flat slicing, N = 1, P = 0, A = 0, Pi = 0, Q = 1) every clock-sector stress vanishes (W(0) = F(0) = 0,
   W'(0) = 0, Q - 1 = 0), and E4 gives Lambda = 3 H^2 as its only condition (lines b). E2 holds with A = 0 for every
   a0 because W'(0) = 0. None of a0, b, mu_K, gamma_L appears in the background conditions.
3. Known answers (KAV1 R3), reproduced: W = p^2/(2K) + p^3/(3 K a0) + ...; the Legendre dual is
   J = (a0^2/K)[u - ln(1+u)] = A^2/(2K) - A^3/(3 K a0) + ...; F = A_c Pi^6/(30 b^4) near 0 (lines c).
4. The quadratic Hessian of the clock sector about the background, in (K|P|, Pi, Q), is diag(-1/K, 0, mu_K^2/K): free of
   a0, b and Lambda. So the map T_s: a0 -> s a0 (Lambda, b, mu_K, L* fixed) sends every background and every linear
   solution to a solution (lines e). This is the scaling map under which a0 and rho_DE move separately, on the sector
   that a cosmological consistency condition could read.
5. The static weak branch with Lambda (Schwarzschild-de Sitter source GM/r^2 - Lambda r/3): the law's flux function
   x mu(x) = x^2/(1+x) is a monotone bijection of [0, inf), so a solution exists and is unique for every (a0, Lambda, M);
   the turnaround radius (3 GM/Lambda)^(1/3) is a0-free (lines d). No solvability condition links a0 and Lambda.
6. Bianchi: nabla_m (Lambda g^mn) = 0 identically for constant Lambda on an arbitrary metric (line b'); each additive
   piece is a scalar density, so each sector's stress is conserved on its own shell with no condition on the constants.
   The constraint algebra (DOF1: 6 first class, 12 second class) has the same rank for every value of the constants.

**What WOULD link them** (each already graded on the ledger): a four-form a0 (K208, free ratio); a multiplier enforcing
the target (K532; SLOT W = 4, K010 / K014); J(0) = Lambda (K205, KAV1 R1 / R2: zero mode or kappa ~ 1); sequestering
(K206, five orders short); a0 following a dark-energy field (AZT1: G0 FAILS); one scale for W and F (C6 below).

**Attacks.** Hidden assumption: that the static weak branch carries Lambda as GR's Schwarzschild-de Sitter source;
placed inside or outside mu, the existence argument is the same. Frame / gauge: the separability is a statement about
the Lagrangian density, gauge-free. Background: de Sitter, its linear sector and the static branch were checked; a
background with P != 0 everywhere (galaxies) contains a0 through u = |A|/a0 but Lambda only as a source, so again no
condition. Solar System / AZT1 / windows: no number produced. Circularity: none (nothing is fixed).

**Decoy test.** Every target passes equally: the construction is kappa-blind (T_s maps any kappa to any other).

**Status: KILLED** - a0, Lambda and b enter the action as additively separable constants and the background and linear
sector are blind to a0 and b, so no equation, constraint or Noether identity relates them. Ledger rows: K205, K010,
K014, K532, K534, K206, K208, K595, K665; KAV1 R0-R3 (reproduced as known answers).

---

## C2 HYP: hyperbolicity, ghost-freedom, sound speeds, convexity, clock inertia (frozen 691232003d; worked 2026-12-05)

**Starting assumption.** Requiring real, subluminal characteristics, positive kinetic terms, convex W and F and a
positive clock inertia, on both sides of the screen and around de Sitter, could bound a dimensionless combination
containing a0.

**Script.** `scripts/verify_c2_hyp.py` -> `.out` (18 / 18 PASS); `--mutate` -> `_MUTATE.out` (2 FAIL, exit 1).

**Derivation, step by step.**
1. W'' = 1 / (K (1 - x)^2), x = K|P|/a0: positive on the whole domain; a0 is the unit of its own argument.
2. The Legendre dual: J'/A = 1/(K(1+u)), J'' = 1/(K(1+u)^2), u = |A|/a0. The static operator div(mu grad Phi) has
   eigenvalues mu(u) = u/(1+u) (transverse) and d(u mu)/du = (u^2 + 2u)/(1+u)^2 (longitudinal): elliptic for u > 0,
   degenerate only at u = 0, for every a0.
3. F: f'' = A_c q^4 >= 0 (q <= 1/2) and 1 (q >= 1), q = Pi/b; the C^4 layer's convexity is taken from the record
   (RMF1, AC21), not recomputed here.
4. The screen's coefficient on the quadratic branch: 1 + gamma_L F' = 1 + K L*^2 Pi/2 = 1 + (I3)(2 I2)(q)/2 with
   I3 = Lambda L*^2, I2 = K b/Lambda: positive, no a0.
5. Dust branch (DOF1 section 4): c_s^2 = (Qbar - 1)/Qbar in [0, 1) for Qbar >= 1; inertia chi = (Qbar^2 mu_K^2 + k^2)/(K Qbar) > 0:
   functions of Qbar and k/mu_K only.
6. Schwarzschild-de Sitter static clock: the operator's degenerate surface (u = 0) is the turnaround radius
   (3 GM/Lambda)^(1/3), where Lambda first meets the law: its position is a0-free.
7. Scale test: each condition, written in its dimensionless argument, is unchanged under a0 -> s a0 (7 lines). The
   domains those arguments take on solutions (u in [0, inf) by C1's bijection, q >= 0, Qbar >= 1) do not depend on I1.
   De Sitter's quadratic order is blind to a0 and b (C1 line e).

**Attacks.** Hidden assumptions: frozen-coefficient (local, linear) health; the khronon-metric mixing (the -K rho Jeans
term of KSC1) and backgrounds with P != 0 at nonlinear order are not computed; neither contains a0 at quadratic order
about de Sitter. Frame / gauge: conditions are on scalar invariants (u, q, Qbar). Background: Minkowski, de Sitter,
dust FRW, static law branch, SdS. Solar System / AZT1 / windows: no number. Circularity: none. The mutation shows the
test bites: a clock inertia shifted by (a0^2/Lambda) mu_K^2/K would mix scales and fails.

**Decoy test.** Every target passes equally (kappa drops out of every condition).

**Status: KILLED** - every health condition of the action is homogeneous in a0 (a0 is the unit of the argument it
reads), so no hyperbolicity, ghost, sound-speed, convexity or inertia condition bounds I1. Ledger rows: K177, K178,
K280, K273, K143, K694, K699; DOF1, G8 package, RMF1 (consistent).

---

## C3 FOL: foliation / extrinsic curvature on de Sitter (frozen 691232003d; worked 2026-12-05)

**Starting assumption.** The khronon of this action has a definite acceleration A and expansion theta in each slicing
of de Sitter, and its law sector (which reads |A| against a0 and saturates at K|P| = a0) might be regular, or
consistent between slicings, at one ratio a0/H only.

**Script.** `scripts/verify_c3_fol.py` -> `.out` (all PASS, exit 0); `--mutate` (Newtonian H^2 r for the static
acceleration) -> `_MUTATE.out` (2 FAIL, exit 1). A first run failed line 1 on a sympy Abs simplification (the same line
failed in both modes, so it was a script fault, not a result); fixed by writing |A| = -N d_r ln N, rerun; both outputs
committed are the rerun's.

**Derivation, step by step.**
1. Static slicing: N = sqrt(1 - H^2 r^2), |A| = H^2 r / sqrt(1 - H^2 r^2), theta = 0. Flat cosmological slicing:
   N = 1, A = 0, theta = 3H. The action's own de Sitter solution (C1) is the cosmological one: there the law sector is
   off (A = 0) and a0 is never compared with anything.
2. On the static clock (taken as a test field): K|P| = a0 u/(1+u) -> a0 at the horizon for every a0 > 0 (P reaches W's
   wall); the law sector's energy J(A) integrated over the static slice's proper volume diverges toward the horizon as
   C/eps with C = 2 pi a0/(H K) > 0. So regularity (M1) holds only at a0 = 0: no positive kappa is selected.
3. Crossover |A| = a0 at H r_x = beta/sqrt(1 + beta^2), beta = a0/H, beta^2 = 3 I1 = 3 kappa^2/(8 pi): it exists for
   every kappa and fixes nothing.
4. M2: the static |A| equals the cosmological theta/3 = H at H r = 1/sqrt(2), with no a0 in it.
5. M3: identifying a0 with a slicing quantity built from H gives a0 = f H, kappa = f sqrt(8 pi/3): f = 1 -> 2.894,
   1/2 -> 1.4472, 1/(2 pi) -> 0.4607, 2 -> 5.789, 3 -> 8.683, 1/(4 pi) -> 0.2303. 1/2 needs f = sqrt(3/(32 pi)) = 0.1727,
   which no slicing quantity supplies. Every M3 value has kappa^2 of odd pi weight (the record's HT pi-parity, L4).

**How it differs from the HT controls.** K455, K327, K392, K361, K163 identify a0 with a temperature or surface
gravity of a test observer; here the acceleration is the khronon's own A entering W through E2, and M1 tests the action's
own law-sector energy at the horizon. The difference does not survive: M1 selects only a0 = 0, and M3 is an HT row
with a new label (a0 = f H). K024 (khronon universal horizon in SdS: Lambda cancels) is the nearest control and agrees.

**Attacks.** Hidden assumption: the static khronon is a test field; with back-reaction the static clock is not a
solution of E3 near the horizon at all (its law-sector energy diverges), which strengthens M1's negative. Frame: the
answer depends on the slicing chosen, and the action's own background chooses the cosmological one, where the law is
off. AZT1 (constant a0) and the Solar System: untouched. Circularity: none.

**Decoy test.** The natural slicing set reaches sqrt(2 pi/3) (f = 1/2), the Milgrom 0.4607 (f = 1/(2 pi)) and the
Milgrom 5.789 (f = 2), and does not reach 1/2. MENU.

**Status: KILLED** - regularity of the law sector at the static horizon selects only a0 = 0, slicing consistency is
a0-free, and identifying a0 with a slicing quantity is an HT menu (a0 = f H) that reaches three decoys and not 1/2.
Ledger rows: K455, K327, K392, K361, K163, K024, K025, K110; KVR1 R06 / R07.

---

## C4 SCL: scale symmetry / dimensional reduction (frozen 691232003d; worked 2026-12-05)

**Starting assumption.** A derivation of kappa needs a symmetry-breaking condition that is not a choice of units.

**Script.** `scripts/verify_c4_scl.py` -> `.out` (all PASS); `--mutate` (b given dimension M L^-2) -> `_MUTATE.out`
(1 FAIL, exit 1).

**Derivation, step by step.**
1. At c = 1 the constants (K, Lambda, a0, b, L*, mu_K) have dimensions (L M^-1, L^-2, L^-1, M L^-3, L, L^-1). The
   dimension matrix has rank 2, so there are exactly 4 independent dimensionless invariants:
   I1 = a0^2/Lambda = kappa^2/(8 pi), I2 = K b/Lambda, I3 = Lambda L*^2, I4 = mu_K^2/Lambda (rank 4: they span all).
2. The mass-unit scaling (K -> K/s; P, Pi, b, lambda n.P -> s x) multiplies the whole Lagrangian by s: a covariance
   with unchanged equations (matter's action scales with it). The length scaling is ordinary dimensional analysis.
3. The clock rescaling tau -> c tau leaves n, A = -D ln Q and Pi unchanged; only the dust term (Q - 1)^2 breaks it, so
   mu_K's term is what fixes the clock's unit. No term fixes P's unit apart from the unit coefficient of P.A.
4. Status of each invariant: I2 = 1/2 by the ADOPTED identification b = rho_DE (KAV1: not derivable); I1 FITTED;
   I3 = 6.49e-17 at L* = 25 pc (fitted, from the globular-cluster floor); I4 = 9.63e24 at mu_K = 1e9 / Mpc (P9, chosen
   after the data). No equation of the action fixes any of them.
5. C1 line e: a0 -> s a0 at fixed (Lambda, b, mu_K, L*) is a symmetry of the background and the linear sector, so I1 is
   a modulus there. Any condition fixing it must come from nonlinear order (where a0 first appears, -A^3/(3 K a0)) or
   from outside the action. The c-free limit carries CFG893's S_lambda, as on record.

**Attacks.** Hidden assumption: c = 1 with no hbar (classical action); restoring hbar adds the Planck length and
invariants carrying hbar, which the law does not contain (HE family). Frame / background: none. Circularity: none.

**Decoy test.** Every target passes equally (a classification fixes no value).

**Status: KILLED** - the action has four dimensionless invariants and no equation fixes any of them; I1 is a modulus of
the background and linear sector, so there is no symmetry-breaking condition inside the action. Ledger rows: K515
(CFG893), K086, K298, K755, K759, K764, K606, K609.

---

## C5 PIW: pi-weight of the action's normalisation K = 4 pi G (frozen 691232003d; worked 2026-12-05)

**Starting assumption.** Every coefficient of the action is written with K = 4 pi G, so the pi-content of a relation
among them can be tracked as a weight, and the weight of kappa^2 = 8 pi I1 decides which kinds of relation can give 1/2.

**Script.** `scripts/verify_c5_piw.py` -> `.out` (all PASS); `--mutate` (Lambda = 4 pi G rho, a planted factor 2 in
the Einstein coupling) -> `_MUTATE.out` (4 FAIL, exit 1).

**Derivation, step by step.**
1. With G = K/(4 pi) and rho_DE = Lambda/(2K): kappa^2 = 8 pi a0^2/Lambda = 8 pi I1. The action's coefficients
   (1/(4K), Lambda, a0, b, gamma_L = K L*^2/2, mu_K, A_c) have pi-weight 0; kappa^2 has weight +1 relative to I1.
2. Local relations (weight 0): any relation the action's local equations could impose with algebraic coefficients gives
   I1 algebraic, so kappa^2 = 8 pi x algebraic: transcendental, never 1/4. kappa = 1/2 needs I1 = 1/(32 pi), which is
   not algebraic. (Values of W's logarithm at algebraic points are not covered by this line; a relation landing on
   1/(32 pi) through them would be a coincidence of transcendentals, not a selection.)
3. Horizon / period relations a0 = q pi^m H (H^2 = Lambda/3): kappa^2 = (8/3) q^2 pi^(2m+1), odd weight, never
   rational (the record's HT pi-parity, L4 / LN5 / CFG263; K614's restricted theorem).
4. Relations written with G in place of K: a0^2 = q G rho_DE gives kappa^2 = q exactly; with the full-sphere K,
   kappa^2 = 4 pi q; with the Gauss flux divided by a solid angle Omega0, kappa^2 = 4 pi q / Omega0. So kappa^2 is
   rational only when the vacuum's source is read through one division of K by a solid angle in pi Q (Omega0 = 4 pi:
   per steradian), AND then q = 1/4 must still be supplied: the kinematic factor (1/2)^2. That is premise A in KFP1's
   two parts, P2 (per steradian) and P1 (the factor 1/2), and KAV1's "saturation force squared equals G rho_DE c^2 / 4".
5. The alt footing: kappa_DE^2 = 1/(4 Omega_Lambda(t)) involves a state, not a coefficient: no relation inside the
   action can produce it. An action-level mechanism can only fix kappa against rho_DE.

**What is new against the record.** The pi-parity results on record are stated for horizon identifications (L4, K614)
and for standard lengths (KFP1 R1-R7, KVR1's structural reading). Here the same obstruction is written as a weight
carried by the action's own coefficients, which covers every local relation the action could impose (C1-C4, C6)
at once, and shows that the only exit (weight 0 for kappa^2) is G in place of K, i.e. premise A's per-steradian
count. It is a selection rule, not a value.

**Attacks.** Hidden assumption: "natural" relations have algebraic (or Q pi^m) coefficients; a relation with an
arbitrary transcendental coefficient escapes the rule but is then a fit, not a selection. Frame / background: none.
Circularity: reaching 1/2 needs premise A by name. Solar System / AZT1: untouched.

**Decoy test.** Local (K-type) relations reach sqrt(2 pi / 3) (I1 = 1/12) and 5.789 (I1 = 4/3), never 1/2. Horizon
relations reach both Milgrom values and sqrt(2 pi / 3), never 1/2. G-type relations reach 1/2 (q = 1/4) and 0.6
(q = 9/25) alike, and their simplest member q = 1 gives kappa = 1 (outside the canonical 2 sigma window). Without
premise A's factor, G-type is a MENU. 1/sqrt(pi) is reached by no class with a rational of height <= 32.

**Status: CONDITIONAL (needs X = premise A by name: the per-steradian reading of G and the kinematic factor 1/2);
without X a MENU.** Under the frozen rule this does not lift the lane word: the record already holds this conditional
(KFP1 T6). Kept as an in-action selection rule. Ledger rows: K614, K843, K848, L4 / LN5 / CFG263; KFP1, KVR1, STR1,
"Premise A Is a Unit".

---

## C6 ONE: one energy scale for the clock sector (frozen 691232003d; worked 2026-12-05)

**Starting assumption.** The stiffness scale b of F and the law's energy scale a0^2/K of W are one scale of the clock
sector, b = r a0^2/K with r fixed by the action's own structure; with b = rho_DE adopted this fixes I1.

**Script.** `scripts/verify_c6_one.py` -> `.out` (all PASS); `--mutate` -> `_MUTATE.out` (2 FAIL, exit 1). The first
twin (rho_DE written as Lambda/K) did not bite, because kappa(r) = sqrt(4 pi / r) does not depend on how rho_DE is
written; it was replaced, before any result was graded, by a planted G = K/(8 pi), which bites. Both outputs committed
are from the replaced twin; the change is stated in the script's docstring.

**Derivation, step by step.**
1. b = r a0^2/K and b = rho_DE give a0^2 = K rho_DE / r, so kappa^2 = a0^2/(G rho_DE) = 4 pi / r.
2. R_nat (frozen): r = 1 (equal energy scales) -> kappa = 2 sqrt(pi) = 3.5449 (KAV1's exponential-carrier value);
   sqrt(K b) = a0 (the acceleration scale of b equals a0) -> r = 1 again, 3.5449; a saturated P (|P| = a0/K) over the
   de Sitter radius giving a charge (a0/K) H = b -> kappa = sqrt(6 pi) = 4.3416. All outside every measured window.
3. 1/2 needs r = 16 pi, which carries pi (C5: a weight-0 r cannot give 1/2).

**Attacks.** Hidden assumption: that b = rho_DE is a real identification rather than a convenient scale (KAV1: it is
ADOPTED, not derived; it equals rho_DE only at kination in the clock-as-dark-energy reading). Background: the onset of
F (Pi ~ b) is never reached on the screened side, where gamma_L F' >> 1 sets in at Pi ~ 2/(K L*^2), about 1e16 rho_DE
(I3 = 6.5e-17), so the "one scale" has no dynamical role in the screen as run. Circularity: none. Windows: MISS.

**Decoy test.** Over rational r of height <= 32: r = 6 gives sqrt(2 pi / 3) and r = 3/8 gives 5.789 (Milgrom 2H);
no rational r gives 1/2. A MENU that reaches two decoys.

**Status: KILLED** - the natural one-scale matchings give kappa = 3.545 or 4.342 (MISS on both footings' windows), 1/2
needs r = 16 pi, and rational r reaches the decoys sqrt(2 pi/3) and 5.789. Ledger rows: KAV1 R2 (3.545, exponential
carrier), K595 (the stiffness term's own vacuum: TRADE with L*), K665.

---

## C7 WAL: the action's own clock wall in de Sitter (ADDED 2026-12-05, written and committed BEFORE its algebra)

**Why added.** C1 and C4 leave one place where a0 could meet Lambda inside the action: nonlinear order, where a0 first
appears. The extreme nonlinear limit of the law sector is |A| -> infinity, where the Legendre dual J(A) of the adopted
W grows linearly, J -> (a0/K)|A|. That makes a thin layer across which l = ln Q jumps by Delta_l cost a finite surface
energy sigma = (a0/K)|Delta_l| - a "clock wall" whose tension is set by a0 alone. No ledger row used the law's own
large-|A| asymptote as a tension (the membrane rows K008, K089, K144, K149, K365, K562 use four-form membranes or
inserted tensions).

**Statement (frozen here).** Starting assumption: a static spherical clock wall of tension sigma = (a0/K) Delta_l in
de Sitter, matched by Israel's condition for a Z2-symmetric thin wall, 1/R^2 = H^2 + (K sigma/2)^2 (K sigma/2 = 2 pi G
sigma; GENERAL KNOWLEDGE, UNVERIFIED HERE, quoted for domain walls in de Sitter), with Delta_l and R fixed by the
action's own structure, would fix a0/H. Computed: (i) the tension limit of J over a layer of width w -> 0; (ii) kappa as
a function of (Delta_l, R/R_H); (iii) the natural set: Delta_l in {ln 2 (Q from 1 to 2 or 1/2), 1 (one e-fold of the
rate)}, R/R_H in {1/sqrt(2) (C3's M2 radius), 1/2}; (iv) the decoy test over that set and over rational R/R_H of height
<= 32 at Delta_l = 1. Kill tests: MENU / TRADE if (Delta_l, R) are not fixed by the action; hidden assumption that the
wall carries a pure tension (RMF1 assumed [Q] = 0, so a jump in Q lies outside its corner class).

**C7 result (worked 2026-12-05, after the entry above was committed at 495e7633e8).**

**Script.** `scripts/verify_c7_wal.py` -> `.out` (all PASS); `--mutate` ((K sigma)^2 for (K sigma/2)^2) ->
`_MUTATE.out` (4 FAIL, exit 1). The first run stopped on a numerical root finder returning a complex value (exit 1, no
graded line affected); the root was replaced by its exact form x = 1/sqrt(1 + 3/(128 pi)) and the script rerun; the
committed outputs are the rerun's.

**Derivation.** (i) lim_{w->0} w J(Delta_l / w) = (a0/K) Delta_l: the wall tension is set by a0 alone (J/|A| -> a0/K).
(ii) Israel: a0 = (2H/Delta_l) sqrt(1/x^2 - 1), x = R/R_H, so kappa = (2/Delta_l) sqrt(1/x^2 - 1) sqrt(8 pi/3): a wall
exists for every a0 (any x < 1). (iii) Natural set: (1, 1/sqrt 2) -> 5.789 (= 2 sqrt(8 pi / 3), the Milgrom 2 H decoy);
(1, 1/2) -> 10.03; (ln 2, 1/sqrt 2) -> 8.35; (ln 2, 1/2) -> 14.47. (iv) 1/2 at Delta_l = 1 needs x = 0.99629, a wall
0.37 % inside the horizon, for no structural reason; no rational x of height <= 32 hits any target within 0.1 %.

**Attacks.** Hidden assumptions: the wall's surface stress is taken as a pure tension (not computed from T^W + T^P;
RMF1's corner class assumed [Q] = 0 and found the action's only surface layer to be a dust-like polarization skin with
zero surface stress, so a tension wall may not be a solution at all); Z2 symmetry; a thin wall. Background: de Sitter
only. Circularity: none. AZT1: untouched.

**Decoy test.** The most natural point lands exactly on the Milgrom 2 H decoy (5.789); 1/2 needs a tuned radius. MENU.

**Status: KILLED** - the law sector's clock wall has tension (a0/K) Delta_l, but Israel's condition leaves (Delta_l, R)
free (a TRADE), its most natural point is the decoy 5.789, and 1/2 needs a wall tuned to 0.37 % of the horizon; its
pure-tension stress is also outside the action's corner class (RMF1). Ledger rows: K008, K089, K144, K149, K365, K562
(membrane class); RMF1 (junction conditions).
