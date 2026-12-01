# QLR1 frozen criteria: can a quantum loop factor (pi-even, 1/(16 pi^2)) cancel GR's odd pi and give kappa = 1/2?

Frozen 2026-12-01, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. A derivation search under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. Footing: rho = rho_DE (symbolic; its
measured value is never used). kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field component, never a
particle. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. Premise A is not an input.

## 0. Why, and what the record holds

PID1 (closure_2026_12_01/PID1_premise_A_pi_degree, origin 02de7597cd): every GR + rho construction is pi-odd, so none
gives 1/2. Its limits named quantum loop factors (pi-even) as uncovered. The owner asked to try that route.

Record, checked first (register): ħ-laden closures K325 (equipartition), K460 (BH 1/4 carries hbar), K498 (owner's
entropy-quarter route, SCOPED NO-GO hbar), K607 (spin-torsion); K351 (a0 absent from the on-shell action, hbar^0
fingerprint); K616 (the law is hbar-free); CKN / holographic: K131, K179 (g*-dependent), K343 (saturation identity iff
Z^2 = 32 pi/3, O(1) chosen), K373; anomalies K094, K119, K123 (a_E ~ 3e122 needed), K169, K306, K307, K331-K333;
Coleman-Weinberg K298; zero-point K228, K335; Planck-cutoff tails K031-K035.

What is new: (i) a dimensional theorem for the whole loop class; (ii) an engine over the one escape it leaves (counts
that cancel the loop's hbar), graded by pi-degree as in PID1.

## 1. Part 1, the dimensional theorem (fixed now)

Inputs G, c, hbar, rho. Claim to compute: the dimension matrix (M, L, T) has a one-dimensional null space, so there is
exactly one dimensionless group, Pi = hbar G^2 rho / c^5 (rho / rho_Planck). Any mechanism using only these inputs and
pure numbers gives kappa = F(Pi). An hbar-free kappa needs F independent of Pi. A term at loop order L in a theory
whose only coupling is G carries (hbar G)^L, hence Pi^L at the length c / sqrt(G rho): it either vanishes from an
hbar-free kappa or makes kappa hbar-laden. Word: **LOOPS DECOUPLE** if this holds (every loop term carries Pi^L,
L >= 1), else **LOOPS ENTER**. Known answer: Donoghue's one-loop correction to Newton's potential,
(41 / (10 pi)) hbar G / (c^3 r^2), evaluated at r = c / sqrt(G rho), is (41 / (10 pi)) Pi.

## 2. Part 2, the escape: counts that cancel Pi (grammar fixed now)

A pure loop factor survives in an hbar-free kappa only if a dimensionless count N proportional to 1/Pi multiplies it.
The grammar:
- vacuum-energy templates u(m), a field of mass m: V1 Coleman-Weinberg, one real scalar, m^4 c^5 / (64 pi^2 hbar^3)
  (log dropped); V2 cutoff loop, m^4 c^5 / (16 pi^2 hbar^3); V3 thermal (Stefan-Boltzmann, one boson, k T = m c^2),
  pi^2 m^4 c^5 / (30 hbar^3).
- counts N: N1 = 1 (one field); N2 = S_dS, the Gibbons-Hawking entropy of rho's own de Sitter space (pi R^2 c^3 /
  (hbar G), R^2 = 3 c^2 / (8 pi G rho)); N3 = S at the premise length c / sqrt(G rho) (pi c^5 / (hbar G^2 rho)),
  flagged CIRCULAR (premise A's length).
- links from mass to acceleration: a0 = r m c^3 / hbar, r in {1, 1/2, 1/(2 pi), 2 pi}.
- closure: rho c^2 = N u(m) fixes m; then kappa = a0 / (c sqrt(G rho)).

That is 3 x 3 x 4 = 36 combinations. For each: hbar-free (kappa contains no hbar, G, rho, c)?, circular?, kappa, and its
pi-degree (smallest n in {1, 2, 4} and integer j with kappa^n / pi^j free of pi, as in PID1). Admissible = hbar-free and
not circular.

**Part 2 words.**
- **NO HBAR-FREE LOOP ROUTE**: no admissible combination.
- **PI-ODD SURVIVES**: admissible combinations exist and none has j = 0. Then none can be 1/2 (Lean for kappa^2 = q pi;
  Lindemann otherwise).
- **MENU WITH PI-FREE VALUES**: some admissible combination has j = 0. Reported: the values, whether any equals 1/2
  exactly, and the option space (36 equal weights; a menu is never a hit under rules section 4).
- **DETERMINATE 1/2**: every admissible combination gives exactly 1/2 (then S4 is required before any claim).

## 3. Known answers (all must pass, else NOT EVALUABLE)

- KA1 the null space of the (M, L, T) matrix of (hbar, G, rho, c) is spanned by (1, 2, 1, -5).
- KA2 Donoghue at r = c / sqrt(G rho) equals (41 / (10 pi)) Pi.
- KA3 S_dS = 3 / (8 Pi) (pi cancels in the de Sitter entropy).
- KA4 CKN saturation, (4 pi / 3) ell^3 u = ell c^4 / (2 G) with u = rho c^2, gives rho = 3 c^2 / (8 pi G ell^2): the loop
  cutoff drops out (K343's identity).
- KA5 N1 combinations are hbar-laden (the record's hbar closures).

## 4. Twins (separate MUTATE run; the scorer exits 1 when every twin bites)

- TW1: S_dS without its 1/hbar (classical area count). Every N2 combination must turn hbar-laden.
- TW2: the loop factor 1/(16 pi^2) replaced by 1/(16 pi) (pi-odd). V2's j values must change.
- TW3: a planted template u = 4 m^4 c^5 / (3 hbar^3) with N2 and r = 1 (built so kappa^4 = 1/16 x rational). The engine
  must report it as j = 0, proving it can see a pi-free value.

## 5. Lean

QLR1.lean (Mathlib, `lake env lean` in fable_independent_2026/lean_2026): the exponent vector (1, 2, 1, -5) solves the
dimension equations; S_dS's coefficient 3/8 (pi cancels); kappa^2 = q pi != 1/4 for rational q (irrational_pi); the
pi-exponent bookkeeping of the admissible combinations. QLR1_MUTATE.lean (a fact flipped) must fail.

## 6. Register and reporting

One row K852 (family per mechanism: HE, class per word) in a separate commit; kappa_campaign_lee.py rerun.
Allowed: "loops decouple; the one escape (entropy counts) ...". Forbidden: "kappa derived", "quantum gravity excludes".
