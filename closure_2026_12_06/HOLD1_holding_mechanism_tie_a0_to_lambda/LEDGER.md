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
