# QLR1 RESULT: can a quantum loop factor cancel GR's odd pi and give kappa = 1/2?

**Part 1 word: LOOPS DECOUPLE.** G, c, hbar and rho form exactly one dimensionless group, Pi = hbar G^2 rho / c^5
(rho / rho_Planck, about 1e-123 for rho_DE). A loop term in gravity carries Pi^L. It is either negligible, or it leaves
hbar in kappa.
**Part 2 word: PI-ODD SURVIVES.** The one escape is an entropy count proportional to 1/Pi, which cancels the loop's
hbar. It gives 12 hbar-free values, and every one carries an odd power of pi, so none is 1/2. The reason is structural:
a 4D vacuum energy goes as m^4, so the loop factor 1/(16 pi^2) = (4 pi)^-2 enters kappa^2 as (4 pi)^-1, which is
pi-odd. Lean shows the same holds in any D.

Criteria: CRITERIA.md, frozen and committed alone (fb5b47f421) before any script; sha256 in CRITERIA_SHA256.txt. No
amendments. Script qlr1.py; output qlr1.out / .json, exit 0. MUTATE run qlr1_MUTATE.out / .json exits 1 as required.
Lean QLR1.lean compiles (compile.txt, exit 0); QLR1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Part 1: loops decouple

- **One dimensionless group.** The (M, L, T) dimension matrix of (hbar, G, rho, c) has a one-dimensional null space,
  spanned by (1, 2, 1, -5). So any mechanism built from these inputs and pure numbers gives kappa = F(Pi).
- **Each loop order costs one power of Pi.** At the length c / sqrt(G rho), the L-loop gravitational factor
  (hbar G / c^3 ell^2)^L equals Pi^L exactly for L = 1, 2, 3. Donoghue's one-loop correction to Newton's potential
  becomes (41 / (10 pi)) Pi.
- **So loops cannot set kappa.** An hbar-free kappa keeps only the Pi^0 part, which is the classical result. PID1 showed
  that part is pi-odd. A loop either adds about 1e-123, or it leaves hbar in kappa, which the rules exclude (section 1.5;
  K616: the law is hbar-free).

## Part 2: the one escape, counts that cancel Pi

A loop factor survives in an hbar-free kappa only when a count N proportional to 1/Pi multiplies it. The grammar was:
- 3 vacuum templates: Coleman-Weinberg, a cutoff loop, and thermal (Stefan-Boltzmann);
- 3 counts: one field, the de Sitter entropy of rho's own space (S_dS = 3 / (8 Pi); pi cancels in it), and the entropy
  at the premise length (circular);
- 4 links from mass to acceleration, a0 = r m c^3 / hbar with r = 1, 1/2, 1/(2 pi), 2 pi.

| count | result |
|---|---|
| one field (12 rows) | all HBAR-LADEN: kappa depends on hbar, G, rho, c (agrees with the record's hbar closures) |
| S_dS (12 rows) | all hbar-free; kappa^2 = algebraic x pi^j with j in {-3, -1, 1, 3}; none j = 0 |
| premise-length S (12 rows, circular) | kappa^4 = algebraic x pi^odd; none 1/2 (not admissible anyway) |

The admissible values (S_dS row) are:

| link r | Coleman-Weinberg | cutoff loop | thermal |
|---|---|---|---|
| 1 | 6.406 | 4.530 | 1.687 |
| 1/2 | 3.203 | 2.265 | 0.844 |
| 1/(2 pi) | 1.020 | 0.721 | 0.269 |
| 2 pi | 40.25 | 28.46 | 10.60 |

Four of them fall in the measured window [0.227, 0.607] or near it (0.269, 0.721, 0.844, 1.020). None is 1/2, and none
can be, because each has kappa^2 = q pi^odd. j = +-1 is in Lean (irrational_pi); j = +-3 follows from Lindemann.

**Why the loop factor cannot help.** It is pi-even in the energy density, but kappa is a square root of an energy-density
ratio, and a vacuum energy goes as m^4. So 1/(16 pi^2) reaches kappa^2 as 1/(4 pi), which is odd. In D dimensions the
loop factor (4 pi)^(-D/2) reaches kappa^2 as (4 pi)^(-1) for every D (Lean: loop_parity_D). The thermal pi^2 / 30
behaves the same way. The 2 pi links add pi^2 to kappa^2, which does not change the parity. Only a pi-odd vacuum
coefficient would reach j = 0. TW2 shows that: with 1/(16 pi), the cutoff template gives j = 0. No 4D loop has an odd
coefficient.

## Checks

- Known answers KA1-KA5 pass:
  - the null vector (1, 2, 1, -5);
  - Donoghue = (41 / (10 pi)) Pi;
  - S_dS = 3 / (8 Pi);
  - CKN saturation gives rho = 3 c^2 / (8 pi G ell^2) with the loop cutoff dropping out (K343);
  - the one-field rows are hbar-laden.
- Twins bite:
  - TW1 (S_dS without 1/hbar): every S_dS row turns hbar-laden.
  - TW2 (1/(16 pi^2) -> 1/(16 pi)): the cutoff template's degrees shift, and j = 0 appears.
  - TW3 (planted template): the engine reports kappa = 2^(1/4) with j = 0, so it sees a pi-free value when one exists.

## Limits

- The grammar is a grammar. Two-loop vacuum coefficients, mixed loop x tree terms with extra dimensionless couplings
  (g^2, a species number N fixed by a model), and non-perturbative factors (instantons, e^(-8 pi^2/g^2)) are outside it.
  A free coupling or a free N would be a TRADE under S6 anyway (K179, K843).
- The entropy count N2 is posited as the multiplicity of the vacuum. That is a holographic assumption, not a derivation.
  It is what makes hbar cancel, and the record's CKN rows (K131, K343) carry the same assumption.
- No second prediction (S4) is attempted, because no 1/2 exists.

## Register

Row K852 (family HE, class menu with the 12 admissible values, half 0) is appended to kappa_attempts_register.csv in a
separate commit.
