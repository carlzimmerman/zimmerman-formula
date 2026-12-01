# ISO1 frozen criteria: is there an isotropic principle that gives a0 = c^2 / (2 l), l = c / sqrt(G rho)?

Frozen 2026-12-01, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. Under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. kappa = 1/2 and 5.41 FITTED. Cold dark
energy is a gravitating field component, never a particle. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 0. Why

CUB1 (K855) showed that premise A has two layers, the length l = c / sqrt(G rho) and the factor in a0 = c^2 / (2 l), and
that no cube principle supplies either. The owner (2026-12-01): "look for an isotropic principle that gives c^2/2l
then".

Record checked first: K104 (vacuum Jeans frequency is 0), K203 (postulates incl. Jeans, MENU), K275 ("G per solid angle"
local source, CLOSURE), K288 (Ito 1/2, VOID), K848-K855 (KPE1 ... CUB1; PID1 K851 covers 84 GR + rho constructions).
ISO1 is new in splitting c^2 / (2 l) into an isotropic length and an isotropic factor, in adding Newtonian dynamical
lengths (Jeans, free-fall) and direction averages, and in testing each half on its own.

## 1. Split

a0 = f c^2 / L with L = c / sqrt(lambda G rho). Then kappa = f sqrt(lambda) and kappa^2 = f^2 lambda. Premise A is
lambda = 1, f = 1/2.

## 2. Part L: isotropic dynamical lengths for a uniform medium

Each length must appear in an equation of motion or field equation of the uniform medium. Rows:
- Poisson length c / sqrt(4 pi G rho);
- reduced Jeans length 1 / k_J with c_s = c (k_J^2 = 4 pi G rho / c_s^2);
- Jeans wavelength 2 pi / k_J;
- free-fall length c t_ff, t_ff = sqrt(3 pi / (32 G rho));
- Gauss-ball tidal length (tidal rate 4 pi G rho / 3);
- de Sitter radius sqrt(3 / Lambda), Lambda = 8 pi G rho / c^2;
- Einstein-static radius, R^2 = c^2 / (4 pi G rho_m) for dust;
- Schwarzschild ball: 2 G (4 pi / 3) rho R^3 / c^2 = R;
- Raychaudhuri focusing rate 4 pi G (rho + 3p/c^2) for w = -1;
- Einstein-equation length, 8 pi G rho.
Also two non-dynamical rows, scored but flagged:
- the dimensional length c / sqrt(G rho), lambda = 1 (not in any equation: premise A);
- the per-steradian Poisson length, lambda = 4 pi / (4 pi) = 1 (Poisson's source counted per unit solid angle; PEV1 Q0
  and K275: a unit convention).
Part L word: **ISOTROPIC LENGTH FOUND** if a dynamical row has lambda = 1 (pi-degree 0 and value 1). Otherwise
**NO ISOTROPIC LENGTH c/sqrt(G rho)**, reported with every lambda and its pi-degree.

## 3. Part F: isotropic factors f

- F1 uniform acceleration from rest to speed c over distance L: f = 1/2. Kinematic; needs no mass.
- F2 Rindler: horizon at distance L, f = 1.
- F3 circular motion at speed c, radius L: f = 1.
- F4 Gibbons-Hawking / Unruh conversions: f = 2 pi, 1 / (2 pi).
- F5 surface gravity with r_s = L: f = 1/2. Needs a mass M with 2 G M / c^2 = L.
- F6 escape speed c at L: f = 1/2. Needs a mass.
- F7 photon sphere at L: f = 1/3. Needs a mass.
- F8 isotropic direction averages applied to a^2, f = sqrt(N): N = <|cos|> = 1/2, <cos^2> = 1/3, one-sided flux 1/4,
  one-sided cos^2 flux 1/6. These need a population of movers.
Admissibility, declared now:
- F5-F7 need a mass. Under isotropy the mass of a uniform medium is (4 pi / 3) rho R^3 (PEV1 Q1), which changes lambda.
  They are scored with lambda taken from the length, and flagged "needs a mass".
- F8 needs movers. A w = -1 vacuum has T_mu_nu proportional to g_mu_nu, the same in every frame, with no momentum
  density in any frame. So F8 is inadmissible for rho_DE. It is flagged "needs movers" and scored.
- F1-F4 are admissible.
Part F word: **ISOTROPIC 1/2 FACTOR EXISTS** if an admissible f = 1/2. Otherwise **NONE**.

## 4. Overall word (frozen)

- **ISOTROPIC PRINCIPLE GIVES c^2/2l**: some admissible (dynamical L, admissible f) pair gives kappa = 1/2 exactly.
- **HALF ONLY: THE LENGTH IS NOT ISOTROPIC**: Part F has an admissible 1/2, but no dynamical length has lambda = 1, and no
  admissible pair gives 1/2.
- **NO ISOTROPIC PRINCIPLE**: neither.
Every pair is reported with kappa, its pi-degree j (kappa^2 = algebraic x pi^j) and its window status on both footings
(canonical 0.417 +- 0.095, alt 0.345 +- 0.078, CFG493; never pooled).

## 5. Known answers (all must pass, else NOT EVALUABLE)

- KA1 de Sitter lambda = 8 pi / 3; Poisson lambda = 4 pi.
- KA2 free-fall: c t_ff gives lambda = 32 / (3 pi).
- KA3 F1: v^2 = 2 a L with v = c gives a = c^2 / (2 L).
- KA4 numerical direction averages: <|cos|> = 1/2, <cos^2> = 1/3, one-sided flux 1/4 (to 1e-8).
- KA5 the dimensional row with F1 reproduces ELM1's c7.V2 = 1/2.

## 6. Twins (MUTATE=1; exit 1 when all bite, chain6 convention)

- TW1 admit the per-steradian length as dynamical: the overall word must change (it should give 1/2 with F1).
- TW2 admit F8 for the vacuum and drop the dynamical requirement on the dimensional length: the word must change.
- TW3 replace Poisson's 4 pi with 1: the word must change.

## 7. Lean

ISO1.lean (Mathlib): F1's algebra (c^2 = 2 a L gives a = c^2 / (2 L)); kappa^2 = (1/4) q pi is never 1/4 for rational q
(irrational_pi); per-steradian Poisson gives (4 pi) / (4 pi) = 1. ISO1_MUTATE.lean flips two and must fail.

## 8. Register

Row K856 (family PS), appended in a separate commit after the result.
