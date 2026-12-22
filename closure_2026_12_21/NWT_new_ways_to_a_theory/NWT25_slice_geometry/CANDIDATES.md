# NWT25 candidates, class, proofs to attempt and rules for the words

Committed alone, before any script or number of this lane. Criteria: `../FROZEN_CRITERIA_NWT22_25.md` (row NWT25) and sections 2 and 3 of
`../FROZEN_CRITERIA_NWT8_17.md`. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical
(a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled. The value of kappa is not touched. The cold component is cold dark energy.
Disclosed: the arguments below were found by hand while reading the record, so this is not blind.

## 0. Record check (not repeated here)

| record | what it closed | use here |
|---|---|---|
| FA2 (11-07) | polynomial gradient term acts at small radius only (C4); keys on the local field length fail | cited |
| PAR1 (11-10) | necessary conditions on a parent action, functions allowed | cited |
| L3K1 (12-01) | the term (theta^3 + lambda^3 abs(a)^3)^(2/3) and its twin T1 (2a^2 - (beta/2) theta^2 - c abs(a)^3/theta): both have the deep limit AND Newton's limit; L3K1 fails at Saturn, Cassini and FRW | on record; counted as members of the class below |
| TCN1 (12-01) | every action theta^2 f(a/theta) with beta > 0: tachyon (FRAGILE on canonical); the law itself cannot be built there at any finite beta | cited for health |
| ARA3, ARA7 (12-03) | kernels sharp enough for the planets fail other gates | cited for survivors |
| X14B (12-05) | extra fields (Clebsch, solid, vector): other field content | outside the class |
| DRV1, FPC1 (12-10) | form B's static function is s - 2 sqrt s + 2 ln(1 + sqrt s), s = (g/a0)^2 | the target |
| MK1, AKD1, TK1, TDK1, FLK1, CODEX curvature clock, JCL1, WID1 | stiffness keys on the offset, the acceleration, the expansion (FLK1: every twice-differentiable key), the tide, the slice curvature | cited; only the finite-order statement for keys at rest is new |
| CWJ1, TFX1 (12-20), RICD1, WEYL1 | areas, fluxes, Weyl and Cotton in de Sitter: about kappa | not touched |

New here: a classification with "no free function" as the hypothesis. No lane found on record states it.

## 1. The class

Slices with lapse N, metric h_ij, a_i = D_i ln N, K_ij, R_ij, eps_ijk, D_i. Action = Int dt d^3x sqrt(h) N L.
- **Scalars:** any full contraction I of a_i, K_ij, R_ij and their D-derivatives. Its ORDER p is the number of spatial derivatives (a: 1,
  R_ij: 2, Cotton: 3, D: 1, K: 0 in p, 1 in q). Parity even or odd; time reversal even in q unless said.
- **C0 (sums):** L = finite sum of c_j times products of REAL powers of scalars, each regular on the fields used. abs(a)^3 is in C0.
- **C1 (composites):** L an algebraic function of finitely many scalars: roots of sums (areas), ratios, roots of polynomials.
- **R (at rest):** K_ij = 0. **M (clock moving):** the uniform expansion theta is active and its equation (uniform momentum) is solved.
- Numbers c_j are allowed and counted. Excluded: functions chosen point by point, extra fields, 1/D operators (NWT8), matter in L.
- **Premise P:** light bends as mass pulls, so on static solutions both potentials are equal. Weak field: Phi/c^2 to leading order at fixed g/a0.

## 2. Theorems to attempt

- **T1 (the law, C0 and C1, R and M, every order).** Put both potentials equal and take a uniform field g. Two local Lagrangians with the
  same field equation differ there by a constant plus a term linear in g. The law's is g^2 - 2 a0 g + 2 a0^2 ln(1 + g/a0); the class gives an
  algebraic function of g. ln is not algebraic, so NONE. Lean core: no polynomial relation between x and ln x.
- **T2 (deep limit plus Newton, C0, R).** On a uniform field a C0 action is a finite sum of real powers of g. Small g is ruled by the
  smallest power, large g by the largest. The deep limit needs smallest 3, Newton largest 2. Contradiction. The same by stretching a solution
  by L at fixed potential: a term of order p goes as L^-p, exactly, with no weak-field step. Lean core: power sums.
- **T3 (symmetry).** (i) N fixed, h -> W^2 h with W(x): sqrt(h) abs(a)^3 is invariant; find every other invariant with at most two
  derivatives beyond the first, so what exactly makes the cubic unique is stated. (ii) Whether Einstein's terms R, K_ij K^ij - K^2 and a^2
  can share it. (iii) Horava's weight (N -> W^3 N) keeps a kinetic term but then a_i shifts: do the two exclude each other? (iv) which
  regime a finite sum is symmetric in.
- **T4 (a switch, C0).** On the exact expanding background a, R_ij, shear and Cotton vanish, so only powers of theta survive; the theta key is closed
  by FLK1 and TK1 for every twice-differentiable function. For the rest: in a flat rotation curve every scalar of order p goes as r^-p, so
  the stiffness is S0 + a polynomial in 1/r of degree P. Chebyshev's theorem bounds how far a polynomial that equals S0 at 1/r = 0 can be
  held down over a range of radii. Needed (record): stiffness 17.0 per Mpc on the web, at most 1.00 / 0.765 in KiDS hosts, both squared. The
  range is 2 to 200 kpc; also 1 kpc to 3 Mpc and 5 to 50 kpc. Output: the least order P. Cotton is zero for any spherical slice.

## 3. Members to grade at step 5 (planets, health)

| id | L beyond Einstein's (static part) | class | numbers |
|---|---|---|---|
| A0 | 2a^2 - c abs(a)^3 | C0, R | 2: the exact 2 that cancels Newton, and c |
| A1 | 2a^2 - 2 abs(a)^3 / sqrt(a^2 + k^2) | C1, R | 2, one shape chosen |
| A2 | 2a^2 - 2 [abs(a) sqrt(a^2 + k^2) - k abs(a)] (an area) | C1, R | 2, one shape chosen |
| A3 | 2a^2 - 2 abs(a)^3 / (abs(a) + k) | C1, R | 2, one shape chosen |
| T1m | L3K1's twin (c abs(a)^3/theta) | C0, M, one negative power | read from the record |
| L3 | L3K1 | C1, M | read from the record |
| N1 | 2a^2 - (beta/2) theta^2 + c1 theta abs(a)^3 + c2 theta^2 a^4 | C0, M, whole powers of theta | 4 |

k is set by the deep limit (g^2 = a0 g_N). Steps: high-field limit; extra pull at Saturn against 7.0e-15 m/s^2 (record); Cassini tide by the
QUMOND integral with the field 1.778e-10 m/s^2 against 5.2e-27 s^-2 (a stand-in for the exact solver; control: 2.4645e-26 for nu_RAR,
canonical, within 3 per cent); largest gap from the law in dex over g_N/a0 = 1e-3 to 1e3; convexity (well-posed static equation); for the M members the
sign of the clock's quadratic action from TCN1's dispersion at the cancelling value 2.

## 4. Words, frozen

One word per target, since the question has three. Headline = the three words.
- **(a) the law:** NONE IN THE CLASS if T1 holds for C0 and C1. ONE FOUND if a member equals the law exactly.
- **(b) the deep limit:** the members already on record mean the bare limit exists, so the word says what it is worth: ONE FOUND, NO SURVIVOR if
  members have the limit and every graded one fails planets, health or a gate already on record; ONE FOUND if a graded member passes both
  steps; plus the T2 word for C0 at rest: NONE if proved.
- **(c) the switch:** NONE IN THE CLASS for C0 if the least order P exceeds 6 (Horava's highest) on both footings for every range and the theta
  part is closed by the record; ONE FOUND if an order of 6 or less can do it; NOT EVALUABLE for C1.
- A composite shape (C1) is a choice from an endless list. It is printed as "one shape chosen", never as derived.
- Ends of the lane: T1 broken by an algebraic member; T2 broken by a finite sum; a switch of order 6 or less.

## 5. Controls and breakers

- Control 1: the law's function gives back the law's flux. Control 2: nu_RAR's tide. Control 3: T1m's flux equals L3K1's stated s^3 - s^2 = x^3.
- Control 4: the Chebyshev order from a direct small linear program at P = 2, 4, 6 agrees with the formula.
- MUTATE (exit 1, word changes): the target's logarithm replaced by its algebraic look-alike (the target of A3), so T1's test finds a member and
  (a) becomes ONE FOUND; and the needed switch lowered to 1.2, so (c) becomes ONE FOUND.
- Lean: log not algebraic; power sums; the invariance bookkeeping. The twin claims the opposite of each and must fail.

Expected: (a) NONE 0.95; (b) ONE FOUND, NO SURVIVOR 0.85; (c) NONE 0.75.
