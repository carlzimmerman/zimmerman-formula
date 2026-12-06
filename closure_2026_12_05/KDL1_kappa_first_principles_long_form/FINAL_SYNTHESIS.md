# KDL1 FINAL SYNTHESIS: a first-principles search for kappa inside form B's clock-field action

> kappa = 1/2 is FITTED and stays FITTED in the record until the owner decides otherwise. 5.41 is FITTED. Footings never
> pooled (canonical a0 = 9.3603e-11 m/s^2 against rho_DE; alt a0 = 1.1312e-10 m/s^2 against rho_crit). Rule 6 and P9
> stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. This lane adopts nothing and
> changes no gate word.

**Lane word (frozen meaning, FROZEN_CRITERIA.md section 4): NONE: KAPPA STAYS FITTED.**

No candidate derives kappa or bounds it. One candidate (C5) is CONDITIONAL, and its condition is premise A by name,
which by the frozen rule does not lift the word: the record already holds that conditional (KFP1 T6).

## 1. The candidates

| id | one-line statement | result | status | decoy test | ledger rows |
|---|---|---|---|---|---|
| C1 VAR | the action's equations, constraints or Bianchi identity link a0 to Lambda or b | Lagrangian additively separable in the constants; de Sitter's only condition Lambda = 3H^2; quadratic Hessian diag(-1/K, 0, mu_K^2/K) is free of a0, b, Lambda; a0 -> s a0 maps background and linear solutions to solutions; static branch with Lambda solvable for every (a0, Lambda, M); KAV1 R3 reproduced | KILLED (independent constants) | every target passes equally (kappa-blind) | K205, K010, K014, K532, K534, K206, K208, K595, K665; KAV1 |
| C2 HYP | hyperbolicity, ghost, sound-speed, convexity, inertia conditions bound I1 | every condition depends on a0 only through its own argument (u = \|A\|/a0, x = K\|P\|/a0); F through q = Pi/b; screen through K L*^2 Pi; dust through Qbar, k/mu_K; SdS degenerate surface is the a0-free turnaround | KILLED (kappa drops out) | every target passes equally | K177, K178, K280, K273, K143, K694, K699; DOF1, RMF1 |
| C3 FOL | regularity or slicing consistency of the law sector on de Sitter fixes a0/H | static slicing: P saturates and the law's energy diverges toward the horizon as C/eps, C = 2 pi a0/(HK): regular only at a0 = 0; slicing consistency a0-free; a0 = f H is an HT menu | KILLED (MENU / HT duplicate) | reaches sqrt(2 pi/3), 0.4607, 5.789; not 1/2 | K455, K327, K392, K361, K163, K024, K025, K110 |
| C4 SCL | a symmetry-breaking condition, not a unit choice, fixes an invariant | rank 2 dimension matrix, four invariants: I1 = kappa^2/(8 pi) FITTED, I2 = K b/Lambda = 1/2 ADOPTED, I3 = Lambda L*^2 = 6.5e-17, I4 = mu_K^2/Lambda = 9.6e24; none fixed by an equation; I1 a modulus of the linear sector | KILLED (a classification) | every target passes equally | K515, K086, K298, K755, K759, K764, K606, K609 |
| C5 PIW | the pi-weight of the action's K = 4 pi G normalisation decides which relations can give 1/2 | kappa^2 = 8 pi I1, all coefficients weight 0: local algebraic relations never give 1/2; horizon relations have odd weight; only a relation read through G = K/(4 pi) (one division by the full solid angle) with q = 1/4 supplied gives 1/2 | CONDITIONAL (needs premise A by name); without it a MENU | K-type reaches sqrt(2 pi/3); horizon reaches both Milgrom values; G-type reaches 0.6 as easily as 1/2 and gives 1 at q = 1 | K614, K843, K848, L4 / LN5 / CFG263; KFP1, KVR1, STR1 |
| C6 ONE | one energy scale for W and F, b = r a0^2/K | kappa = sqrt(4 pi/r): natural matchings give 3.545 and 4.342 (MISS); 1/2 needs r = 16 pi | KILLED (MISS and MENU) | rational r = 6 -> sqrt(2 pi/3), r = 3/8 -> 5.789 | KAV1 R2, K595, K665 |
| C7 WAL (added) | the law's own clock wall (tension (a0/K) Delta_l) in de Sitter fixes a0/H | tension exact; Israel gives kappa = (2/Delta_l) sqrt(1/x^2 - 1) sqrt(8 pi/3) with (Delta_l, x) free; natural point gives 5.789; 1/2 needs x = 0.99629 | KILLED (TRADE and MENU) | most natural point is the Milgrom 2H decoy | K008, K089, K144, K149, K365, K562; RMF1 |

Scripts: `scripts/verify_c1_var.py` ... `verify_c7_wal.py`, each with a `.out` (all PASS, exit 0) and a `_MUTATE.out`
(at least one FAIL, exit 1). Lean: `lean/KDL1.lean` (exit 0, no sorry; the identities kappa^2 = 8 pi a0^2/Lambda,
kappa = 1/2 iff a0^2/Lambda = 1/(32 pi), the G-type, K-type and one-scale forms); `lean/KDL1_MUTATE.lean` fails.

## 2. The single most informative result, and why it is not a mechanism

No mechanism survives. The least circular output is a pair of structural statements about this action, and they
point the same way.

**(a) I1 = a0^2/Lambda is a modulus of everything a cosmological condition could read (C1, C4).** The action is
additively separable in (Lambda, a0, b, mu_K); its de Sitter background and the whole quadratic sector around it are
blind to a0 and b, because W = p^2/(2K) + p^3/(3 K a0) + ... and F = A_c Pi^6/(30 b^4) + ... start beyond second order
(KAV1 R3, reproduced). So a0 -> s a0 at fixed Lambda maps every background and linear solution to a solution. Every
health condition reads a0 only as the unit of its own argument (C2). A condition fixing I1 would have to come from
nonlinear order on a non-trivial background, or from outside the action.

**(b) In the action's own normalisation, 1/2 is unreachable by any local relation (C5).** Because the action is written
with K = 4 pi G, every coefficient has pi-weight 0 and kappa^2 = 8 pi I1 has weight +1. A relation with algebraic
coefficients gives kappa^2 = 8 pi x algebraic; a horizon relation a0 = q pi^m H gives odd weight; and the only route to
kappa^2 = 1/4 is a relation written with G = K/(4 pi), i.e. one division of the Gauss flux by the full solid angle, plus
the kinematic factor q = (1/2)^2. Those are premise A's two parts (KFP1 P2 and P1). The same rule says the menus the
other candidates produced are not accidents: C3 and C7 land on horizon values (sqrt(2 pi/3), 0.4607, 5.789), C6 on
K-type values (3.545, sqrt(2 pi/3)), because those are the weight classes their constructions live in.

A corollary on footings: an action-level relation can only fix kappa against rho_DE (Lambda is a coefficient;
rho_crit = rho_DE / Omega_Lambda(t) is a state of one epoch, and a0 is constant, AZT1). A mechanism inside this action
therefore predicts the canonical footing; "1/2 against rho_crit" (kappa_DE = 0.6043) has no in-action class at all.

**How this connects to each sector.** Einstein + Lambda: Lambda is a separate coefficient with divergence-free stress
(C1 line b'). W: a0 enters only as the unit of K|P| and |A| (C1, C2), and its large-|A| asymptote gives a wall tension
a0/K (C7). F: b enters only at sixth order and as the unit of Pi; the screen as run sets in at Pi ~ 2/(K L*^2), about
1e16 rho_DE, so b = rho_DE has no dynamical role in the screen (C6). Dust (Q - 1)^2: fixes the clock's unit, mu_K is a
separate invariant (C4). Multiplier lambda n.P: a constraint with no constant (C1). Matter: minimally coupled, enters
only through K.

## 3. What cuts for a derivation and what cuts against it, at equal strength

For: (i) the action does contain a0 and rho_DE in three places (Lambda, W, b), so a hidden relation was a fair
question; (ii) C7 shows a0 has a sharp geometric meaning inside the action (the tension per e-fold of clock rate of a
thin clock wall, a0/K), which no ledger row used; (iii) C5 shows that kappa^2 is rational exactly when the vacuum is read
through G rather than K, which is a definite structural target for any future term; (iv) nonlinear order on non-trivial
backgrounds was not exhausted (section 4).

Against: (i) the separability and the linear-sector modulus (C1, C4) are exact, so any link must be put in as a new
term, which is then a choice; (ii) every health condition is scale-free (C2), so stability cannot select a value; (iii)
every construction that produced a number produced a menu whose natural members are named decoys (C3, C5, C6, C7);
(iv) 1/2 is reached only by reading the source per steradian with the factor 1/2 supplied, which is premise A, already
shown on the record to be a unit choice (STR1, "Premise A Is a Unit"); (v) the windows do not separate 1/2 from several
decoys (CFG493's 9.3 % floor), so even a candidate landing on 1/2 could not be told from a menu by data today.

## 4. Where this could still break (open mathematical gaps)

1. **Nonlinear order on non-trivial backgrounds.** C1 and C2 are exact at the background and quadratic orders and on
   the static branch; a condition at cubic and higher order around a galaxy embedded in de Sitter (where a0 first
   appears and Lambda is a source) was not searched beyond C1's existence argument (unique static solutions for every
   (a0, Lambda, M)).
2. **The khronon-metric mixing** (the -K rho Jeans term of KSC1) and the spectrum about P != 0 backgrounds were not
   recomputed; neither contains a0 at quadratic order about de Sitter.
3. **The blend's C^4 layer** convexity was taken from the record (RMF1, AC21), not recomputed.
4. **The clock wall's stress tensor** (C7) was assumed to be a pure tension; RMF1's corner class excludes a jump in Q,
   so the wall may not be a solution at all.
5. **Transcendental coincidences** (C5): a relation using values of W's logarithm could land on 1/(32 pi) only as a
   coincidence of transcendental numbers; this is not excluded by a theorem here.
6. **Jump rules past shock formation** (SHK1, RMF1, BL2D3): the action does not fix them; a jump rule chosen outside the
   action could carry a0 and Lambda together, but it would be a rule, not a derivation.

## 5. Observational tests that bear on it, with what the record already holds

- **a0 against redshift.** Any in-action mechanism ties kappa to Lambda, so a0 is constant (AZT1: form B's high-z
  prediction is Delta = 0.00 dex; L189Z1's DESI-envelope rows are the law's, not form B's). A measured drift of a0
  following rho_DE(z) would point outside this action (AZT1: no healthy carrier on record).
- **The Milky Way curve.** KDR4 (folder KAP1): canonical best 0.580, envelope 0.4675-0.7350; alt best 0.4825, envelope
  0.3875-0.6075. Both contain 1/2; the canonical envelope also contains 1/sqrt(pi), 0.6 and 0.6043, and lies above
  the Milgrom 0.4607. The curve does not separate 1/2 from three of the decoys.
- **The combined value.** CFG493: 0.417 +- 0.095 canonical, 0.345 +- 0.078 alt; a 9.3 % shared-systematics floor; the
  kernel choice moves every route by 0.06-0.09 dex, more than the 1/2 vs 1/sqrt(pi) gap (0.052 dex). The record's
  estimate (STR1) is that separating 1/2 from its nearest rivals needs a0 to about 2.8 %.
- **Lensing against dynamics.** G5 and G11c read PASSES (lensing mass = dynamical mass at O(GM)); in this action that
  equality holds for every a0, so it does not bear on kappa.

## 6. What is genuinely new in this lane against the 848 rows

- The statement that the P9 action with the Pi^6 blend is additively separable in its constants and that a0 -> s a0 at
  fixed Lambda is a symmetry of its background and linear sector (KAV1 R3 had the orders; the map and the separability
  check are new), with the static branch solvable for every (a0, Lambda, M).
- A complete scale test of the action's health conditions (no row had done this for the adopted action).
- The law sector on the static de Sitter clock: P saturates at the horizon and the law's energy diverges as
  2 pi a0/(HK eps), so horizon regularity selects only a0 = 0.
- The four invariants with their status (I2 = 1/2 adopted; I3 = 6.5e-17; I4 = 9.6e24).
- The pi-weight rule in the action's own normalisation, which covers every local relation at once, places premise A as
  the unique weight-0 exit, and explains why the other constructions land on decoys; and the corollary that the alt
  footing has no in-action class.
- The law's own clock wall, tension (a0/K) Delta_l, whose most natural de Sitter matching lands exactly on 5.789.

None of these is a derivation, and none changes what the record says about kappa.

## 7. What to test next

1. The cubic-order (a0-carrying) dynamics of the khronon around a static source in de Sitter, with the metric mixing,
   to see whether any solvability or regularity condition appears there (gap 1). Expected by C1's existence argument:
   none; it is the only place left inside the action.
2. The stress tensor of a Q-jump layer from T^W + T^P (gap 4), which decides whether C7's wall is a solution.
3. On the data side, the 2.8 % a0 measurement the record already names (STR1), on the canonical footing, which is the
   footing any in-action mechanism would predict.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
