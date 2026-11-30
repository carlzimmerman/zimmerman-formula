# KPE1 frozen criteria: a premise engine for kappa (which premises force kappa = 1/2, and what stops each?)

Frozen 2026-11-30, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. A derivation search under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`, not a fit. kappa = 1/2 and 5.41 FITTED.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Rule 6 stays ADOPTED.
Adopts nothing.

## 0. Why this lane, and what it adds

The law is a0 = kappa c sqrt(G rho_DE), kappa = 1/2 FITTED. KC1 (KAPPA_CLOSURE_2026-11-03.md) reduced every route to
one missing premise, xi = 1 (premise A: the a0 sector couples through G, not 8 pi G). KAP32 (closure_2026_11_30/
KAP32_derive_the_four, 6b474c32fa) tried eleven named principles in D = 4: none derives 1/2, and its T1 shows a
principle linear in horizon quantities gives sqrt(8 pi / 3) x rational x pi^n, never 1/2.

KPE1 does not repeat KAP32's principles. It adds three things:

1. **Exhaustive grammar from the field equations in general dimension D.** Every coupling is taken from the
   D-dimensional Einstein equation G_ab = 8 pi G T_ab / c^4 (Tangherlini / FRW forms), not from a factor menu. Every
   premise is evaluated as a symbolic function kappa(D), so the dimension screen S3 is automatic.
2. **Two-sector ratios.** The KAPPA_DOORS observation says an exact 1/2 needs pi to cancel between two sectors. The
   grammar includes every ratio of two field-equation couplings as a dressing, so that door is enumerated, not argued.
3. **The inverse question.** Instead of asking whether a principle gives 1/2, the engine lists every premise in the
   grammar that does give 1/2 at D = 4 and names, for each, the wall that stops it (premise A posit, D-tuned,
   sector ratio without a named portal). The output is the set of minimal missing premises.

## 1. The grammar (fixed now)

kappa is defined by a = kappa c sqrt(G rho) for a premise's acceleration a, G the Newton constant in the convention
G_ab = 8 pi G T_ab / c^4 in every D, rho the declared density. Dimension D >= 4 integer (D - 1 space dimensions).
Omega_{D-2} = 2 pi^((D-1)/2) / Gamma((D-1)/2), the unit (D-2)-sphere area.

**Couplings C (rate s^2 = C G rho):**

| id | name | C(D) | source |
|---|---|---|---|
| c0 | BARE (premise A) | 1 | no field equation; a posit |
| c1 | POISSON | 8 pi (D-3)/(D-2) | Newtonian limit of G_ab, nabla^2 Phi = C G rho |
| c2 | FRIEDMANN | 16 pi / ((D-1)(D-2)) | H^2 = C G rho |
| c3 | RAYCH_DUST | 8 pi (D-3) / ((D-1)(D-2)) | -a''/a for dust |
| c4 | LAMBDA | 8 pi | Lambda c^2 = C G rho |
| c5 | RICCI | 16 pi D / (D-2) | R c^2 for the vacuum, R = 2 D Lambda / (D-2) |
| c7 | FORCE_LAW | 8 pi (D-3) / ((D-2) Omega_{D-2}) | coefficient of M / r^(D-2) in the Newtonian force |

(The de Sitter a''/a equals c2 and is not listed twice.)

**Conversions V (acceleration from the rate s and the length L = c / s):**

| id | name | a | kappa contribution |
|---|---|---|---|
| V1 | RATE / dS surface gravity | c s | sqrt(C) |
| V2 | HORIZON_SG (Tangherlini surface gravity of a horizon at L) | ((D-3)/2) c^2 / L | ((D-3)/2) sqrt(C) |
| V4 | THERMAL_UP | 2 pi c s | 2 pi sqrt(C) |
| V5 | THERMAL_DOWN | c s / (2 pi) | sqrt(C) / (2 pi) |
| V6 | GAUSS_BALL (Newtonian field at the edge of a uniform ball of radius L) | c1 G rho L / (D-1) | c1 / ((D-1) sqrt(C)) |
| V7 | ESCAPE (2 x ball) | 2 c1 G rho L / (D-1) | 2 c1 / ((D-1) sqrt(C)) |

**Dressing R:** none, or (C_i / C_j)^p with i != j drawn from the field-equation couplings {c1, c2, c3, c4, c5, c7},
p in {1/2, 1}. A dressing is a "sector-ratio" premise: the a0 sector sees one coupling, the density another.

Premise = (C, V, R). Count: 7 x 6 x (1 + 2 x 30) = 2562 premises. Nothing is added after a number is seen except as
POST HOC in AMENDMENTS.md.

## 2. Per-premise outputs (sympy, exact)

- kappa(D) symbolic; kappa4 = kappa(4) exact; numeric value.
- HALF4: kappa4 == 1/2 exactly (sympy simplify of the difference).
- DCONST: kappa(D) - kappa4 simplifies to 0 for symbolic D (and, as a cross-check, numerically at D = 5, 6, 7, 10).
- pi-weight of kappa4^2 (I8).
- BAND: kappa4 in [0.227, 0.607] (canonical window, CFG493 2 sigma).
- Tags: POSIT_A (uses c0), FORCE_LAW (uses c7), SECTOR_RATIO (R not none), FOOTING (c2 or c5 or c4: a horizon or vacuum
  read; c2 reads the total density, so its kappa is a rho_crit-footing statement; others rho_DE).

## 3. Words per premise (frozen)

- **EXACT CANDIDATE (UNPROMOTED)**: HALF4 and DCONST, no POSIT_A, no SECTOR_RATIO. It would still need S4 (second
  prediction), S6 and the section 8 significance of the campaign rules before any promotion; this lane promotes nothing.
- **D-TUNED**: HALF4, not DCONST (1/2 only because D = 4 is built in; void under S3).
- **POSIT**: HALF4 and POSIT_A (premise A, the X7 door), whatever DCONST says.
- **PORTAL POSIT**: HALF4, SECTOR_RATIO, DCONST, no POSIT_A (needs a named portal that no field equation in the
  grammar supplies).
- **FORCE-LAW 1/2**: HALF4 using c7 without c0: reported apart with its DCONST status (c7(4) = 1 is Newton's G itself).
- **CONSISTENT / MISS**: not HALF4; in or out of BAND (rules section 7; carries no evidential weight).

## 4. Lane words (frozen)

- **EXACT CANDIDATE FOUND**: at least one premise earns EXACT CANDIDATE (UNPROMOTED). Each is then listed with the
  second prediction it would need; nothing is promoted here.
- **CLOSURE OVER THE GRAMMAR**: none does. The lane then states the minimal missing premises: the HALF4 premises with
  fewest elements (R = none first), each with its wall.
- Secondary statement, graded TRUE / FALSE: **PREMISE A IS D = 4 SPECIFIC** — c7(D) = 1 at D = 4 and c7(D) != 1 for
  D = 5, 6, 7, 10 (i.e. "the a0 sector couples through Newton's force constant" equals premise A only in D = 4).
- Secondary statement, graded TRUE / FALSE: **NO D-CONSTANT PI-FREE RATIO**: no single ratio C_i / C_j (or its square
  root) of field-equation couplings is D-independent and equal to 1/2 or 1/4.

## 5. Numerology guard (mandatory)

Over the same 2562 premises, count exact hits at D = 4 for decoy targets {1/4, 1/3, 1/2, 2/3, 3/4, 1, 3/2, 2} and
report the rank of 1/2. Report also exact 1/2 hits at D = 5 (premises re-evaluated in D = 5) as the base rate of
D-tuned hits. The fraction in BAND is reported. A 1/2 that is not more frequent than the decoys carries no preference
from the grammar (reported, not graded).

## 6. Known answers (all must pass, else NOT EVALUABLE)

- KA1 c1(4) = 4 pi, c2(4) = 8 pi / 3, c3(4) = 4 pi / 3, c5(4) = 32 pi, c7(4) = 1.
- KA2 Omega_2 = 4 pi, Omega_3 = 2 pi^2.
- KA3 Tangherlini factor (D-3)/2 = 1/2 at D = 4.
- KA4 (c2, V5, none) gives sqrt(8 pi / 3) / (2 pi) = 0.460659 (k03 / KAP32 P3).
- KA5 (c2, V1, none) gives sqrt(8 pi / 3) = 2.894 (KAP32 P1 / P4 value).
- KA6 (c0, V2, none) gives 1/2 at D = 4 (KC1's xi = 1 reading, PH2 of KAP32).
- KA7 I1: the script contains none of the forbidden constants of rules section 2 (9.3603e-11, 1.1312e-10, 5.7888,
  0.1727, 0.417, 0.465, 0.551) except inside the band edges and the KA checks, which are listed in the script header.
- KA8 I3 scaling: kappa does not depend on G, c, rho (sympy symbols cancel) for every premise.

## 7. Mutation twins (separate run, `_MUTATE` outputs; the scorer exits 1 when a twin bites as expected)

- MT1: Einstein coupling 8 pi -> 4 pi in every field-equation coupling (c1-c5, c7). Expected in advance: premises with
  one field-equation coupling and no dressing move (by 1/sqrt 2 for V1/V2/V4/V5, by 1/sqrt 2 for V6/V7 as c1/sqrt(C));
  pure ratio dressings are unchanged; c0 premises without dressing are unchanged. KA6 must still hold; KA4 must fail.
- MT2: evaluate HALF4 at D = 5 instead of D = 4. Expected: every D-TUNED premise leaves the 1/2 set; DCONST ones stay.
Twin bites = both expectations met. If a twin does not move as stated, the engine is hard-coded: lane VOID.

## 8. Lean

A Mathlib certificate KPE1.lean for the rational facts the words rest on: KA3, the D-rational coupling ratios
(c1/c4 = (D-3)/(D-2), c3/c2 = (D-3)/2, c2/c4 = 2/((D-1)(D-2)), c5/c4 = 2D/(D-2), c1/c2 = (D-1)(D-3)/2 and the others
the engine uses) as identities in D, their values at D = 4 and D = 5, and that each D-TUNED ratio listed is != 1/2 at
D = 5. A mutated copy KPE1_MUTATE.lean (one value flipped) must fail to compile. Claims that rest on pi being
transcendental (a nonzero pi power cannot equal a rational) are cited (Lindemann 1882), not machine-checked, as in KAP32.

## 9. Register

One row K848 (family PS, class per lane word) appended to kappa_attempts_register.csv; kappa_campaign_lee.py rerun;
ledger, .out and .json committed with the result. Never edit another row.

## 10. Reporting language

Allowed: "KPE1: within a 2562-premise grammar built from the D-dimensional field equations, kappa = 1/2 is reached
only by [walls]". Forbidden: "kappa derived", "the 32 pi explained", "the 1/2 comes from de Sitter".
