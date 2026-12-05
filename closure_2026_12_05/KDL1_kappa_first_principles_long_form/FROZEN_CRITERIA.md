# KDL1 FROZEN CRITERIA: first-principles search for kappa inside form B's clock-field action

> kappa = 1/2 is FITTED and stays FITTED in the record until the owner decides otherwise, whatever this lane outputs.
> 5.41 is FITTED. Footings never pooled (canonical a0 = 9.3603e-11 m/s^2 against rho_DE; alt a0 = 1.1312e-10 m/s^2
> against rho_crit). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.
> This lane adopts nothing and changes no gate word.

Committed alone, after INVENTORY.md (e37d8bc8c4) and before any derivation script exists. Changes after this commit go
in an append-only DEPARTURES.md, each entry committed alone before it is used.

**Not blind.** I have read KAV1 (its R3: a0 first appears at third order, b at sixth), KFP1 (kappa = f sqrt(lambda)),
KVR1's structural reading, AZT1 and DOF1 before freezing, and I sketched by hand what candidates C1-C4 are likely to
give. The criteria freeze what is computed and how it is graded, not those expectations.

## 0. The action, units and the target

Units c = 1, K = 4 pi G. The action is RTS1's section 2 as printed (INVENTORY section 0). Its constants are
(K, Lambda, a0, b, L*, mu_K) with gamma_L = K L*^2 / 2, plus the pure numbers of f (A_c = 734183424/8922115) and of W.

Exact conversions used everywhere: G = K / (4 pi); rho_DE = Lambda / (2 K); so

    kappa^2 = a0^2 / (G rho_DE) = 8 pi a0^2 / Lambda,      I1 := a0^2 / Lambda = kappa^2 / (8 pi).

kappa = 1/2 is the same statement as I1 = 1/(32 pi) (KFP1 E2). The canonical footing is the only one an action-level
relation can fix, because rho_crit = rho_DE / Omega_Lambda(t) is a state of one epoch and a0 is a constant of the
action (AZT1). A candidate that returns 1/2 "against rho_crit" is read on the canonical footing as
kappa_DE = (1/2) / sqrt(Omega_Lambda) = 0.6043 (Omega_Lambda = 0.6847), and is graded as that number.

## 1. What "derives kappa" means

A candidate DERIVES kappa when an equation the action already contains (a field equation, a constraint, a Noether or
Bianchi identity, a hyperbolicity / positivity condition of its principal symbol, or a regularity condition of one of
its own solutions) forces one value of I1, with
- (D1) no input equal or equivalent to kappa = 1/2 (xi = 1, Lambda = 32 pi a0^2, G rho_DE = 4 a0^2, J = 1, premise A,
  a per-steradian count, "one element"), and no coefficient chosen to hit a number;
- (D2) no free choice among equally natural options (section 3, the decoy test);
- (D3) no change to the adopted action, or a change stated in one sentence and graded as a NEW TERM whose ledger
  duplicates are named;
- (D4) consistency with a constant a0 (AZT1), the Solar System (G1, G3, G9 as graded), and the measured windows.

A candidate that yields an inequality on I1 (and no value) is a BOUND; it is compared with the windows
(canonical 2 sigma [0.227, 0.607], alt [0.189, 0.501]; KDR4 canonical envelope [0.4675, 0.7350], alt [0.3875, 0.6075]).
A candidate in which kappa does not appear in any condition is "kappa drops out".

## 2. The candidates (frozen statements; worked in this order)

**C1 VAR (variational / constraint coupling).** Starting assumption: the Euler-Lagrange equations of the full action
(g, tau, P, lambda), its Noether (Bianchi) identity, and its constraint chain contain the complete set of relations the
action imposes among its constants. Computed: (a) the mixed derivatives d^2 L / d a0 d Lambda, d^2 L / d a0 d b,
d^2 L / d Lambda d b of the Lagrangian density at fixed fields; (b) the de Sitter background (P = 0, A = 0, Pi = 0,
Q = 1, H^2 = Lambda/3) in E1-E5 with symbolic constants; (c) the Taylor coefficients of W(p) and of its Legendre dual
J(A) to fourth order, and of F(Pi) near 0 (known answers: KAV1 R3, -|A|^3/(3 K a0) and A_c Pi^6/(30 b^4)); (d) the
static weak-field branch with Lambda kept (the law's equation with the de Sitter term); (e) the map T_s: a0 -> s a0 at
fixed (Lambda, b, mu_K, L*) on the background and on the quadratic action. Kill test: if no equation or identity yields
f(a0, Lambda, b) = 0, the candidate is KILLED (independent constants), and the list of terms that WOULD link them is
written with their ledger duplicates.

**C2 HYP (hyperbolicity, ghost-freedom, sound speeds, convexity).** Starting assumption: requiring real, subluminal
characteristics, positive kinetic terms, convex W and F and a positive clock inertia, on the screened side, the law side,
across the switch and around de Sitter, could bound a dimensionless combination of (a0, rho_DE, mu_K, L*, Lambda).
Computed: W'', the Legendre dual's static operator eigenvalues (mu(u) and d(u mu)/du), f'' on the blend's three
pieces, the coefficient 1 + gamma_L F'(Pi), the dust-branch speed (Qbar - 1)/Qbar and its inertia
(Qbar^2 mu_K^2 + k^2)/(K Qbar), the static clock in Schwarzschild-de Sitter (A = GM/r^2 - Lambda r/3) through the
turnaround. Each condition is written in its dimensionless arguments; the scale test is d(condition)/d a0 at fixed
dimensionless arguments, and whether the domain of the arguments realised by solutions depends on I1. Kill test: if
every condition is scale-free in a0 (or in b), kappa drops out: KILLED. If one mixes two scales, it is a BOUND, graded
against the windows.

**C3 FOL (foliation / extrinsic curvature on de Sitter).** Starting assumption: the khronon of this action has a
definite acceleration A and expansion theta in each slicing of de Sitter, and the law's sector (which reads |A| against
a0 and saturates at K|P| = a0) might be regular, or consistent between slicings, at one ratio a0 / H only. Computed: A
and theta in the static and the flat cosmological slicings; the crossover radius where |A| = a0; K|P| and the law
sector's energy density J(A) along the static slice, and its proper-volume integral toward the horizon; three matching
rules: (M1) regularity of J at the static horizon, (M2) equality of the static |A| and the cosmological theta/3,
(M3) identification of a0 with a slicing invariant built from H. Kill tests: if M1-M3 fix no ratio, or fix it only
through a factor f that equally natural slicing quantities move (a0 = f H gives kappa = f sqrt(8 pi / 3), an HT row),
KILLED. The HT rows K455, K327, K392, K361, K163, K024 are the controls.

**C4 SCL (scale symmetry / dimensional reduction).** Starting assumption: a derivation of kappa needs a
symmetry-breaking condition that is not a choice of units. Computed: the dimension matrix of (K, Lambda, a0, b, L*,
mu_K) in (length, mass) at c = 1, its rank and the complete set of independent dimensionless invariants; the field
rescalings (P, tau, lambda) and which coefficient of the action fixes each; for every invariant, whether it is fixed by
an equation, by an adoption, or free. Kill test: if no invariant containing a0 is fixed by an equation, KILLED (a
classification, not a derivation).

**C5 PIW (pi-weight of the action's normalisation).** Starting assumption: since every coefficient of the action is
written with K = 4 pi G, the pi-content of a relation among them can be tracked as a weight, and the weight of
kappa^2 = 8 pi I1 may decide which relations can give 1/2. Computed: the pi-weight w (the exponent of pi when a quantity
is written as (algebraic number) x pi^w x (action coefficients)) of every coefficient of the action, of I1 and of
kappa^2; the weight forced by (i) any relation from the action's local equations with algebraic coefficients, (ii) a
horizon / period relation a0 = f H with f in Q pi^n, (iii) a relation written with G = K/(4 pi) in place of K;
the value of I1 each gives, and which of them can give 1/2. Kill tests: circularity (does reaching 1/2 need premise A
under another name?) and the decoy test.

**C6 ONE (one-scale clock sector).** Starting assumption: the stiffness scale b of F and the law's energy scale a0^2 / K
of W are one scale of the clock sector, b = r a0^2 / K, with r a pure number fixed by the action's own structure; with
b = rho_DE (adopted) this fixes I1. Computed: kappa(r) = sqrt(4 pi / r); r from the action's own natural matchings,
frozen here as the set R_nat = {1 (equal scales); the ratio at which the polarization charge of a saturated P over the
de Sitter radius equals b; the ratio at which the acceleration scale sqrt(K b) of b equals a0}. Kill tests: the value
against the windows (MISS if outside), and the decoy test over r.

Further candidates may be added. Each is a dated entry in LEDGER.md committed BEFORE its algebra is run, with the same
fields as above.

## 3. The attack on every candidate (all mandatory)

For each candidate: the starting assumption in one sentence; the derivation step by step in `scripts/verify_<name>.py`
(sympy, exact where possible; prints PASS / FAIL lines; `--mutate` plants an error that must make at least one line
FAIL and the script exit 1); then: hidden assumptions; frame or gauge dependence; background dependence; Solar System;
constant a0 (AZT1); the windows; circularity; and **the decoy test**.

**Decoy test.** The construction is rerun with the target replaced by each named rival:
1/sqrt(pi) = 0.5642; 0.6; the Milgrom values a0 = H_Lambda/(2 pi) (kappa = 0.4607) and a0 = 2 H_Lambda (5.7888);
sqrt(2 pi / 3) = 1.4472; and 1/2 against rho_crit (kappa_DE = 0.6043). "Equally natural" means: a choice of the same
kind as the one the construction made for its own output, taken from the candidate's frozen natural set (C6's R_nat;
C3's slicing quantities H, theta/3, surface gravity, period 2 pi; C5's weights), or a rational p/q with 1 <= p, q <= 32
where the construction itself uses a rational, or the other footing. If a decoy is reached by an equally natural choice
while 1/2 is not reached by a strictly more natural one, the candidate is a MENU: KILLED. A kappa-blind construction
(kappa drops out) reaches every decoy and 1/2 equally; it is recorded as "every target passes equally".

## 4. Statuses (per candidate) and the lane word

- **PROMISING**: derives one value under D1-D4, survives every attack and the decoy test (then: an interim message to
  the coordinator before anything is built on it).
- **CONDITIONAL (needs X)**: would give one value given a named extra statement X; the entry says whether X is premise
  A, "one element", or a unit choice under another name.
- **BOUND ONLY**: an inequality on I1; the range is compared with the windows.
- **KILLED**: the exact flaw in one sentence (independent constants; kappa drops out; MENU; MISS; circular).

Lane word (frozen meanings):
- **A DERIVATION SURVIVES EVERY CHECK**: at least one candidate is PROMISING after every attack. It would still need an
  independent review before anyone repeats it, and the word "derived" is used nowhere else.
- **CONDITIONAL ON A NAMED PREMISE**: no PROMISING candidate, and at least one CONDITIONAL candidate whose X is NOT
  premise A, "one element" or a unit choice in disguise.
- **A BOUND, NOT A VALUE**: neither of the above, and at least one BOUND ONLY that excludes part of a measured window
  or a decoy.
- **NONE: KAPPA STAYS FITTED**: otherwise. A candidate CONDITIONAL only on premise A (or its disguises) does not lift
  the word above NONE, because the record already holds that conditional (KFP1 T6).

Whatever the word, kappa = 1/2 stays FITTED in the record.

## 5. Compute and hygiene

Symbolic work and small numerics only; no data fit, no network. At most 2 processes, `nice -n 17`, at most 2 GB each;
before any run, `memory_pressure | tail -1` at least 30 % free and at least 157 GB free disk. Files only in this
folder. Commits with explicit paths. Words never written in this lane's prose about the theory: "confirms", "supports",
"rules out", "proves", "closes", "favours", "in favour of"; the theory is never called closed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
