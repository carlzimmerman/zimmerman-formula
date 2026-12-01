# PID1 RESULT: can premise A (the a0 sector sees G rho) come out of GR plus rho?

**Word: PREMISE A NOT REACHABLE FROM GR + RHO.** There are 84 non-circular constructions: local curvature invariants
of FRW backgrounds, Gauss / Poisson constructions, and SGL1's horizons. Every one carries π to an odd power: kappa^2 is
an algebraic number times π or π^3. None gives j = 0, so none can be 1/2. For j = 1 this is certified in Lean from
irrational_pi. For j = 3 it follows from Lindemann (π transcendental), which is cited, not proved here.

Criteria: CRITERIA.md, frozen and committed alone (393b1a7a15) before any script; sha256 in CRITERIA_SHA256.txt.
Amendment A1 (a9cd0e8e0c, before any graded number) adds the control C0. Script pid1.py; output pid1.out / .json,
exit 0. MUTATE run pid1_MUTATE.out / .json exits 1 as required. Lean PID1.lean compiles (compile.txt, exit 0);
PID1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1). kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 stays ADOPTED. Adopts nothing.

## What was graded

kappa = a / (c sqrt(G rho)). Each construction's π-degree is the smallest n in {1, 2, 4} and the integer j for which
kappa^n / π^j contains no π. Curvature invariants are computed from the flat FRW metric with sympy:
- R = 12 H^2 + 6 H'
- R_ab R^ab = 36 H^4 + 36 H^2 H' + 12 H'^2
- Kretschmann = 24 H^4 + 24 H^2 H' + 12 H'^2

| part | constructions | j seen | exact 1/2 |
|---|---|---|---|
| L: H, \|H'\|, \|R\|, (Ric^2), Kretschmann, Raychaudhuri, \|H'\|/H, Hayward; w = -1 ... 1 | 56 (8 are kappa = 0) | 1 | none |
| G: Gauss a = 4 π G rho V/A, four regions at the Hubble, de Sitter, Einstein-static and Jeans lengths; Poisson rate | 17 | 1 (Jeans: 3) | none |
| H: SGL1's fixed-parameter horizons | 11 (2 are 0) | 1 | none |
| C: circular, Gauss at c / sqrt(G rho) | 4 | 1 | none |
| C0: the premise itself, c sqrt(G rho) | 1 | 0 | (kappa 1) |

- **Density routes through GR are π-odd too.** The rules split routes into `odd` (a0 and H only, CFG263: no exact 1/2)
  and `any` (density routes, "can give 1/2"). Over this grammar, every density route that goes through GR's couplings
  lands in the odd class. The "can" needs a coupling GR does not provide.
- **The premise length alone is not enough.** A Gauss construction at L = c / sqrt(G rho) still gives
  kappa = 4 π (V/A), for example 4 π / 3 for the ball (j = 1). Getting 1/2 needs the premise length and also no Gauss
  4 π. That is the Newtonian point-mass reading c^2 / (2L) of KPE1 / D4F1, which is premise A twice over.

## What premise A would need (section 3, reported, no word)

| ingredient outside GR + rho | kappa | j | cancels π | status |
|---|---|---|---|---|
| N1 a Green's-function normalisation 1/(4 π) in the a0 sector's own equation | 1 | 0 | yes | chosen (X7, K843) |
| N2 Gaussian units (G = 1) instead of reduced (8 π G = 1) | 1 | 0 | yes | a convention; a physical a0 cannot depend on it |
| N3 a direct portal lambda rho | free | - | - | TRADE under S6 (K843, CFG911) |
| N4 a solid-angle average, flux / Omega_2 | 0.115 | -1 | overshoots | chosen |
| N5 BH surface gravity c^4 / (4 G M), with M the ball mass at c/H | 1.447 | 1 | no | = SGL1 A3 |

Only N1 and N2 give j = 0, and both are choices of normalisation, not consequences of anything. So premise A says the
a0 sector carries its own normalisation constant, equal to 3/(8 π) relative to Friedmann's coupling, or 1/(4 π)
relative to Poisson's. No equation in GR or the record fixes that constant.

The one door left would be a sector whose own source normalisation is fixed by something non-geometric: a symmetry or
a quantisation condition that puts 1/(4 π) there. Such a sector would also have to make a second prediction (S4).

## Checks

- Known answers KA1-KA6 pass:
  - c H = 2.894 (K327) with j = 1;
  - de Sitter R = 4 Lambda and Kretschmann 8 Lambda^2 / 3, from the computed invariants;
  - the Gauss ball gives (4 π / 3) G rho ell;
  - (1/2) c sqrt(4 π G rho) = 1.772 (KC1);
  - SGL1's 2.894 and 1.447.
- Twins bite:
  - TW1 (8 π G -> 8 G): 51 local constructions become j = 0.
  - TW2 (4 π G -> G in Gauss): the Poisson rate and the Einstein-static rows become j = 0.
  - TW3 (C0 counted as non-circular): the word flips to PREMISE A REACHABLE.
- One code fix was made before the MUTATE run, in section 3 only (no graded word depends on it). N5 had an extra factor
  of the length and printed exactly 0.5. The correct c^4 / (4 G M) is SGL1's A3, 1.447 (j = 1), as the row's record
  column already said.

## Limits

- This is a grammar, not all of physics. Non-minimal couplings, quantum loop factors (1/(16 π^2)), and non-local
  operators beyond Gauss averages are not in it. A loop factor is π-even and could in principle cancel π. Any such
  route needs its own frozen file.
- Background-level only. Perturbations, and constants set by data (Omega_m, H0), are out of scope (rules section 2).
- j = 3 relies on Lindemann's theorem, which is cited, not proved in Lean.

## Register

Row K851 (family PS, class free, half 0) is appended to kappa_attempts_register.csv in a separate commit.
