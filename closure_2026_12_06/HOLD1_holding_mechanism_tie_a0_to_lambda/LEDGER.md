# HOLD1 LEDGER: every candidate and check, killed ones included

> kappa = 1/2 is FITTED and stays FITTED. 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark
> energy is a gravitating field component, never a particle. Adopts nothing.

Criteria: `FROZEN_CRITERIA.md` (a8c966c522). Scripts in `scripts/` share `hold1_common.py` (constants, footing
densities recovered at kappa = 1/2, check bookkeeping). Each script: `python3 <name>.py` -> `<name>.out` (exit 0);
`python3 <name>.py --mutate` -> `<name>_MUTATE.out` (exit 1).

---

## S: checks of the coordinating session's steps 1 and 2

**Script.** `scripts/verify_s_steps.py` -> `.out` (14 / 14 PASS, exit 0); `--mutate` (c -> 1e3 c in S1's coefficient,
a0 -> 10 a0 in S2) -> `_MUTATE.out` (4 FAIL, exit 1).

**Known answers.** v*(0) = 668.53 / 807.93 km/s against the record's 668.5 / 807.9 (CJ1); H0 = 67.400 km/s/Mpc,
Omega_Lambda = 0.6847 from the two footings' densities at kappa = 1/2.

**S1 (step 1, "kappa needs c").** Over {a0, G, rho, H, L*, 1/mu_K, c, M_b} the dimension matrix has rank 3 (5 groups).
No group containing a0 is free of c, of a length and of a mass (sympy: the exponent of a0 is forced to 0). The
mass-free groups that contain a0 need c or one of the theory's two lengths, and the coefficients they would need are:
a0 / (c sqrt(G rho_DE)) = 0.5; a0 / (c H0) = 0.1429; a0 / (G rho_DE L*) = 3.1e8; a0 / (H0^2 L*) = 2.5e7;
a0 / (G rho_DE / mu_K) = 7.8e12 (canonical). **CHECK: HOLDS.** Step 1 survives, and is slightly sharpened: CFG893
showed c-free balances are S_lambda-covariant; here the theory's other lengths (L* = 25 pc, 1/mu_K at P9) are also
shown unable to carry the vacuum to a0 at O(1); only c can.

**S2 (step 2, "c meets a0 and Lambda only at the horizon").** In the law regime (|g| <= a0) any held or orbital speed
obeys v^2 <= a0 r, so v = c needs r >= c^2 / a0. In units of the horizon: c^2/a0 = 5.7888 c/H_Lambda (canonical),
6.9958 c/H0 (canonical against H0), 5.7888 c/H0 (alt); symbolically c H / a0 = sqrt(8 pi / 3) / kappa, which is
sqrt(32 pi / 3) at kappa = 1/2. Inside the horizon a law-regime system moves at most at v/c = 0.4156 (0.3781); at a
radius r, v^2/c^2 <= (r H / c) / 5.79, about 1e-6 at 100 kpc. **CHECK: HOLDS** (for every kappa < sqrt(8 pi/3) = 2.894,
the a0 = cH decoy being the edge). Step 2 survives in this quantitative form: the scale at which the law and c meet at
O(1), c^2 / a0, lies outside the de Sitter static patch, so no static held state inside the horizon carries c at O(1).

---

## H1: rule-level over-determination (frozen a8c966c522; worked 2026-12-06)

**Starting assumption.** The framework's rule set (law; rule 5 with X = 5.41; rule 6 with k = 3 and R_3 = 0.535
R_fold; "a halo is made of the charge its region brought"; v*(z)) might give two independent expressions for one
quantity, so that equating them fixes kappa.

**Script.** `scripts/verify_h1_rules.py` -> `.out` (13 / 13 PASS, exit 0); `--mutate` (q dropped from the 200c virial
relation) -> `_MUTATE.out` (4 FAIL, exit 1).

**Count.** Unknowns per isolated system: M_b, v_200 (r_200), the cold amount, R_3; global: a0, X, k, H. Equations:
E1 (200c virial, v_200^3 = 10 G q M_b H), E2 (law, v^4 = G M_b a0), E3 (rule 6's cold amount at r_200 = rule 5's
X M_b), E4 (rule 6's cold amount inside R_3 = X M_b).
1. **E3 is not independent.** In the deep law, M_dyn(r_200) / (q M_b) = sqrt(v* / v_200) identically (sympy residual 0),
   so "the two rules give the same amount" is E1 + E2 at v_200 = v* = a0 / (10 q H): the record's definition of v*
   (CJ1). With the exact simple law the ratio is [1 + sqrt(1 + 4 q^2 v*/v_200)] / (2q) and equals 1 at v_200 =
   q v*/(q - 1) = 1.18484 v* (known answer reproduced). The over-determination is used up in defining v*.
2. **E4 is S_lambda-covariant.** With exact point-baryon law, E4 alone puts the end of the own share at
   x_t^2 = X (X + 1) in units of r_M (FLD1's criterion (c), reproduced). Rule 6 places R_3 = 0.535 R_fold, and FLD1's
   shell ODE (law plus vacuum, Newtonian) is covariant under S_lambda (sympy). So R_3 / r_M = phi(Psi) with
   Psi = a0^3 / (G M_b H^4) S_lambda-invariant, and E4 fixes Psi: a0 proportional to (G M_b H^4)^(1/3). Mass exponent
   1/3, no c.
3. **Where c enters.** Only by writing a0 = kappa c sqrt(G rho_DE): v*/c = kappa sqrt(3 Omega_Lambda / (8 pi)) / (10 q)
   (sympy). So kappa = 224.2 v*/c (canonical) and 185.5 v*/c (alt); 1/2 needs exactly the record's v*(0) = 668.5 /
   807.9 km/s. kappa is traded for v*, which is itself built from a0 (CIRCULAR if v* were then read from a0).

**Attacks.** Hidden assumption: point baryons and isolated spherical systems (the rules are stated that way; rule 6's
R_3 is a lane construction). Is there a relativistic rule hidden in the set? No: every rule is stated in Newtonian
variables (masses, radii, speeds, H); c appears in none. Frame / background: FRW only through H. Circularity: reading
v* back from a0 would be CIRCULAR. Solar System / AZT1: untouched.

**Decoy test.** Natural rational speeds v*/c in {1/100, 1/300, 1/500, 1/1000} give 2.242 / 0.747 / 0.448 / 0.224
(canonical) and 1.855 / 0.618 / 0.371 / 0.186 (alt): no decoy within 0.5 %, and not 1/2. Nothing selects a speed.

**Status: KILLED (NEWTONIAN; TRADE: kappa exchanged for v*(0), a defined speed built from a0).** The rules'
apparent second expression for the cold amount is the definition of v*; the third-caustic matching is
S_lambda-covariant and returns a0 proportional to M_b^(1/3). Ledger rows: CFG893 (K515) R5-R7; CJ1 lemma; FBC1 rows 7-8.

---

## H2: the law as an output of a one-scale clock sector (frozen a8c966c522; worked 2026-12-06)

**Starting assumption.** Drop W's independent constant: a clock sector with one scale S built from Lambda might have a
static held state whose effective law has an emergent a0 = N sqrt(S) (c = 1), N computed.

**Script.** `scripts/verify_h2_onescale.py` -> `.out` (18 / 18 PASS, exit 0); `--mutate` (an extra s^3/6 planted in the
adopted shape) -> `_MUTATE.out` (3 FAIL, exit 1).

**Derivation.** Static spherical normalisation: K L_eff'(g) = g_N, K = 4 pi G; Newton is L = g^2/(2K).
1. **(a) Analytic one-scale sectors cannot give the law's form.** L_eff = g^2/(2K) - (S/K) j(g^2/S) with j'(0) = 1/2
   (DBI sqrt(1+y) - 1, ln(1+y)/2, (e^y - 1)/2): the leading weak-field power is g^4 (sympy), so g ~ r^(-2/3) and
   v^2 ~ r^(1/3); in general an L_eff analytic in g^2 has an even deep power n >= 4, and flat curves need n = 3. The
   deep law requires a term non-analytic in g^2 (|g|^3). The adopted action has one (W in |P|), which is a choice of
   form, not an output of one-scale structure.
2. **(b) Non-analytic one-scale sectors give the law, with a0 = sqrt(S) / (3 c3).** The three frozen shapes (the
   adopted s^2/2 - s + ln(1+s), s^3/(3 + 2s), (s^2/2)(1 - e^(-2s/3))) all have no s^2 at small s and s^2/2 at large
   s; the adopted shape reproduces g_N = g^2/(g + sqrt(S)) exactly (known answer). Each gives N = 1 only because the
   s^3 coefficient c3 = 1/3 was written into it; c3 is a free shape number of the one-scale ansatz.
3. **The number.** kappa = N sqrt(8 pi S / Lambda). At N = 1: S = Lambda -> 2 sqrt(2 pi) = 5.013 (K738's value);
   S = H^2 -> 2.894 (decoy); S = K rho_DE -> 2 sqrt(pi) = 3.545 (decoy; KAV1 R2, KDL1 C6); S = G rho_DE -> 1 (K154).
   1/2 needs N = 1/2 in the G rho_DE unit: the vacuum read through G, not K, and the factor 1/2: premise A's two parts
   (KFP1 P2 and P1). In the other units 1/2 needs N with a sqrt(pi) (C5's weight rule).

**Attacks.** Hidden assumption: the static AQUAL reduction of the clock sector (the action's static weak limit at
mu_K = 0, RTS1 [R29]); at P9 the static branch is not the action's solution in galaxies (G0), so this is the law-form
question only. Frame: static. Circularity: none (no a0 put in). The question "can the FORM emerge" is answered: only
with a non-analytic term put in by hand, and then its scale is the free number c3.

**Decoy test.** Natural units at the natural normalisation: 5.013, 2.894, 3.545, 1. Two named decoys; 1/2 not reached.

**Status: CONDITIONAL on premise A by name (the G rho_DE unit with the factor 1/2); without it a MENU (2.894, 3.545)
and a TRADE for the shape number c3; LEDGER DUPLICATE in its scale part (K154, K738, KAV1 R2, KDL1 C5 / C6).** New
here: the law's form cannot emerge from any analytic one-scale sector (even deep power), so a one-scale clock sector
must carry a non-analytic |A|^3 term, and its coefficient is exactly where the number lives. Under the frozen lane-word
rule this conditional does not lift the word (premise A, already on the record as KFP1 T6 / KDL1 C5).

---

## H3: a held clock joined to the cosmological clock (frozen a8c966c522; worked 2026-12-06)

**Starting assumption.** A held (static) clock region inside a halo must join the free-fall (comoving) clock of the
expanding exterior; the junction, under the action's own corner conditions (RMF1) or with an added holding stress,
might carry a condition in which c, a0 and Lambda meet.

**Script.** `scripts/verify_h3_junction.py` -> `.out` (14 / 14 PASS, exit 0); `--mutate` (wrong Legendre sign,
W = A J' + J) -> `_MUTATE.out` (2 FAIL, exit 1). Script faults fixed before grading: the first run stopped on sympy
(it could not simplify log(1-x) + log(1/(1-x)) to 0, and `solve` could not handle u and log(1+u) together); the
known-answer line was made numeric (residual 8.9e-16) and the root line was replaced by W(0) = 0 with dW/du > 0. Both
outputs committed are from the fixed script; no graded line changed meaning.

**Derivation.**
1. **Known answer.** The held clock's law-sector normal stress is T_NN = A J'(A) - J(A) = W(P) =
   (a0^2/K)[-x - ln(1 - x)], x = K|P|/a0, whose series is p^2/(2K) + p^3/(3 K a0) (KAV1 R3). W > 0 for every held
   clock with A > 0, and W(0) = 0 with dW/du = (a0^2/K) u/(1+u)^2 > 0.
2. **The junction condition.** On the free-fall side A = 0, P = 0, W = 0. RMF1's set allows no stressed layer; the only
   surface layer is the dust-like polarization skin (surface energy = jump of P_N, zero surface stress). Without the
   skin, [T_NN] = 0 forces W(P_j) = 0, so A_j = 0. With the skin, the thin-shell relation S^ab Kbar_ab = [T_NN] reads
   W(P) = +- sigma A (one-sided or averaged); for the adopted J it has no root with u > 0 in any of the three
   readings tested (residual of one sign at u = 1e-3 ... 1e3). **The action's own junction set can join a held clock
   to the free-fall clock only where the held clock's acceleration vanishes.**
3. **Where that is.** In Schwarzschild-de Sitter with the vacuum's outward pull (8 pi/3) G rho r: with the vacuum
   inside mu, r_0 = (3 M / (8 pi rho))^(1/3), a0-free (the turnaround of KDL1 C2); with it outside mu (deep law),
   r_0^2 = 3 sqrt(G M a0) / (8 pi G rho): a junction exists for every a0, and r_0 -> lambda r_0 under S_lambda. No c.
   For M_b = 6e10 M_sun: r_0 = 0.436 / 2.963 Mpc canonical, 0.384 / 2.570 Mpc alt; the relativistic term there is
   (H0 r_0 / c)^2 <= 4.4e-7 / 3.3e-7. c enters only at that order.
4. **With an added holding stress.** A tension sigma_h on the junction adds one unknown to the one Israel equation:
   sigma_h or R_j stays free (TRADE). This is KDL1 C7 (menu, natural point 5.789) and K497 (a MOND wall matched to the
   vacuum needs sigma = (4/3) a0 / G; nothing supplies it).

**Attacks.** Hidden assumption: the static normal stress of the clock sector is the AQUAL-reduction form W(P) (the
action's static weak limit at mu_K = 0; at P9 the static branch is not a solution in galaxies, G0). The skin's
weight term is written with the static normal acceleration (one-sided or averaged); the sign of the result does not
depend on that choice. Frame: static interior, comoving exterior; the comoving exterior is the action's own
cosmological solution (KDL1 C1). Circularity: none. Solar System / AZT1: untouched.

**Decoy test.** Nothing produces a number without an added tension; with one, KDL1 C7's menu (5.789 natural).

**Status: KILLED (NEWTONIAN: the junction lies at the held clock's zero-acceleration surface, which exists for every
a0 and carries c only at (H r/c)^2 ~ 4e-7; TRADE with an added holding stress; LEDGER DUPLICATE of KDL1 C7 / K497 in
that part).** New here: the action's dust-like skin cannot hold a held/free clock junction anywhere but at A = 0.
Ledger rows: K497, K008, K089, K144, K149, K365, K562; KDL1 C2, C7; RMF1.

---

## H4: the localised-source normalisation (frozen a8c966c522; worked 2026-12-06)

**Starting assumption.** The 4 pi of K = 4 pi G cancels against the 1/(4 pi r) of a point source's Green's function,
which is how a pi-free G M / r^2 arises. If a holding mechanism let the vacuum enter as a localised source, G rather
than 4 pi G might multiply rho_DE without that being premise A by another name.

**Script.** `scripts/verify_h4_localised.py` -> `.out` (11 / 11 PASS, exit 0); `--mutate` (sphere volume 4 pi l^3,
the /3 dropped) -> `_MUTATE.out` (2 FAIL, exit 1). Script fault fixed before grading: `nsimplify` turned
pi^(3/2) sqrt(6)/4 into a product of rational powers of primes, so the static-patch rows were mis-weighted and one
line failed in both modes; `nsimplify` was removed, the rows now read pi-weight 3, and the line passes. No graded line
was read before the fix.

**Derivation.**
1. **Known answers (Gauss, K = 4 pi G).** Point g = G M / r^2 and line g = 2 G lambda / r are pi-free in G; plane
   g = 2 pi G Sigma = K Sigma / 2 and uniform sphere g = (4 pi/3) G rho r = K rho r / 3 are pi-free in K. The Green's
   function 1/(4 pi r) carries flux -1. **The cancellation that gives G happens only for sources localised in at least
   two transverse directions; a uniform density (codimension 0) always enters through K.** The vacuum is uniform.
2. **Making the vacuum a localised source.** a0 = f G m / l^2 with m = rho_DE V gives kappa = f (V / l^3)(l / L_rho),
   L_rho = c / sqrt(G rho_DE). Frozen set (14 rows): l in {R_Lambda, 1/sqrt(Lambda), L_rho}, V in {sphere, static
   patch (pi^2 R^3, known answer), per steradian l^3/3}, f in {1, 2}. Values: sphere at R_Lambda 1.4472 = sqrt(2 pi/3)
   (f = 1) and 2.8944 (f = 2), both named decoys; static patch 3.410 / 6.820 (weight 3); per steradian at R_Lambda
   0.1152 / 0.2303; at 1/sqrt(Lambda) 0.836 / 1.671 (sphere), 0.0665 / 0.133; sphere at L_rho 4 pi/3, 8 pi/3.
3. **pi-weight.** kappa^2 is rational (weight 0) only for the per-steradian volume AND the length L_rho together, and
   then kappa = 1/3 or 2/3, not 1/2. Every GR length (R_Lambda, 1/sqrt(Lambda)) carries (8 pi/3)^(-1/2) from
   Friedmann's coefficient, and every rotationally symmetric volume carries 4 pi/3 or pi^2. 1/2 inside the weight-0
   class needs l = (3/2) L_rho (f = 1) or (3/4) L_rho (f = 2), lengths nothing supplies.

**The precise condition.** G, not 4 pi G, multiplies rho_DE in a localised-source construction if and only if the
vacuum's mass is counted with a pi-free measure (per steradian, i.e. the flux divided by the full solid angle) AND the
distance is measured in the G-length c / sqrt(G rho_DE) rather than a de Sitter length. The first is premise A's part
P2 by definition; the second is the unit in which premise A's statement a0^2 = G rho_DE c^2 / 4 is written. No
construction in the frozen set meets it without naming premise A, and the ones that meet it with it give 1/3 and 2/3;
1/2 then needs premise A's own factor (P1) stated directly.

**Attacks.** Hidden assumption: the localised field is read with the Newtonian Gauss law (at horizon-size l the
weak-field reading is itself an approximation; it only moves rational factors, not pi-weights). Frame: static.
Circularity: none. Footings: the formula kappa = f (V/l^3)(l/L_rho) is footing-free in form; on the alt footing rho is
rho_crit and the same values result.

**Decoy test.** sqrt(2 pi/3) and 2.894 reached by the most natural members (the Hubble-sphere vacuum mass at R_Lambda,
without and with the active factor 2); 1/2 not reached.

**Status: CONDITIONAL on premise A by name (the per-steradian count with the G-length); the mechanism adds nothing to
premise A (inside its class the natural members give 1/3 and 2/3); without it a MENU (sqrt(2 pi/3), 2.894); LEDGER
DUPLICATE of K810 ("the 4pi stays on the source") and K843 (per-steradian coupling in the premise screen).** New here:
the codimension statement (pi-free in G only for sources localised in >= 2 directions) and the two-part condition.
Ledger rows: K810, K843, K725, K182, K746, K433; KDL1 C5; KFP1.

---

## H5 (own): the largest held system, a law-regime system held at speed c (frozen a8c966c522; worked 2026-12-06)

**Starting assumption.** S2 shows c meets the law at O(1) only at the radius c^2/a0. A holding mechanism that carries c
at O(1) must therefore act on the largest held system, one whose holding speed is c. Matching that system to the
vacuum's own horizon might fix a0 / (c sqrt(G rho_DE)).

**Script.** `scripts/verify_h5_largest_held.py` -> `.out` (5 / 5 PASS, exit 0); `--mutate` (horizon radius G M / c^2,
the 2 dropped) -> `_MUTATE.out` (2 FAIL, exit 1).

**Derivation.** Known answers: the de Sitter horizon mass c^3/(2 G H_Lambda) equals the vacuum sphere mass
(4 pi/3) rho_DE R_Lambda^3; the deep-law mass with flat speed c is c^4/(G a0). Natural set: (a) v = c with g = a0 at
R_Lambda gives a0 = c H_Lambda, kappa = sqrt(8 pi/3) = 2.894; (b) c^4/(G a0) = horizon mass gives a0 = 2 c H_Lambda,
kappa = 5.789; (c) the same with the vacuum sphere mass gives 5.789 again (the known-answer identity); (d) r_M of that
mass equal to R_Lambda gives 2.894 again. 1/2 needs the light-speed holding radius c^2/a0 to be sqrt(32 pi/3) R_Lambda
= 2 c / sqrt(G rho_DE): twice the G-length, which no horizon construction supplies (C5 weight rule).

**Attacks.** Hidden assumption: the deep-law relations hold up to horizon scale (they do not: the static clock's A
diverges at the horizon, KDL1 C3, so (a)-(d) are identifications, not solutions). Circularity: none. This is the
"universe as the largest MOND system" reading with a new label (holding at speed c).

**Decoy test.** Every natural member is a named decoy (2.894, 5.789: the Milgrom cH and 2cH values); 1/2 not reached.

**Status: KILLED (MENU; LEDGER DUPLICATE of the a0 = 2 c H family K171, K191, K324, K457, K461 and the a0 = c H
readings K203, K361; HT pi-parity L4).** Useful as an explanation: S2's scale c^2/a0, the only place a law-regime
holding speed reaches c, is where the horizon decoys live; any horizon matching lands in the odd pi-weight class.

---

## H6 (own): dust-stiffness holding of the cold component, the G0 Jeans branch (frozen a8c966c522; worked 2026-12-06)

**Starting assumption.** The cold component is held against its own Jeans collapse (the branch the G8 package charges
to G0) by the dust stiffness. The stiffness carries c (mu_K c is a rate), so a holding condition set at the law's scale
might tie mu_K, and through it a0, to the vacuum.

**Script.** `scripts/verify_h6_stiffness_hold.py` -> `.out` (6 / 6 PASS, exit 0); `--mutate` (P = (mu^2/(2K))(Q - 1)^3)
-> `_MUTATE.out` (2 FAIL, exit 1).

**Derivation.** Clock dust as a k-essence of the clock rate, P(Q) = (mu_K^2/(2K))(Q - 1)^2: n = (mu^2/K)(Q - 1),
rho = (mu^2/(2K))(Q^2 - 1), p = P. Known answers reproduced: c_s^2 = (Q - 1)/Q (DOF1; FBC1 C2); the Jeans wavenumber
k_J^2 = K rho / c_s^2 = mu_K^2 Q (Q + 1)/2 -> mu_K^2 at Q -> 1 (JCL1 [N39]). The holding condition k < k_J is
density-free at leading order and contains no a0 (BLIND). Tying the holding scale to the law, mu_K = n a0 / c^2
(n = 1/2, 1, 2), gives mu_K = 1.6e-5 to 7.8e-5 per Mpc on both footings: 1e-14 of P9's mu_K and 1e-7 of the early-dust
line mu_K >= 198 per Mpc (FBC1 C4 / C5), so the dust would not be cold at z = 3400 (FAILS); and it would trade kappa
for I4 = mu_K^2 / Lambda = n^2 kappa^2 / (8 pi) (KDL1 C4), chosen after the data at P9 (I4 = 9.6e24).

**Attacks.** Hidden assumption: Newtonian Jeans with the gravitating density rho (relativistic corrections are
O(Q - 1)); the action's -K rho mixing term (KSC1) is the record's; no a0 appears in it at quadratic order (KDL1 C2).
Circularity: none. Footings: given per footing above.

**Decoy test.** No number for kappa (BLIND).

**Status: KILLED (BLIND: the stiffness holding condition is a0-free; TRADE for I4 if mu_K is tied to a0; FAILS the
cosmological early-dust line when it is).** Ledger rows: K104 (vacuum Jeans frequency is 0), K346, K595; JCL1 [N39].

---
