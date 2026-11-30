# KPE1 RESULT: a premise engine for kappa

**Lane word: CLOSURE OVER THE GRAMMAR.** No premise in the 2562-premise grammar earns EXACT CANDIDATE. Nineteen
premises give kappa = 1/2 exactly at D = 4, and every one of them goes through Newton's force constant G itself:
either the bare coupling c0 (premise A, a posit) or the force-law coupling c7, which equals G only in D = 4.

Criteria: CRITERIA.md, frozen and committed alone (e22b080b60) before any script; sha256 in CRITERIA_SHA256.txt.
Script kpe1.py; output kpe1.out and kpe1.json, exit 0, 13 s. MUTATE run kpe1_MUTATE.out / .json exits 1 as required.
Lean KPE1.lean compiles (compile.txt, exit 0); KPE1_MUTATE.lean (two values flipped) fails with 2 errors (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## What the engine found

| word | premises |
|---|---|
| POSIT (uses premise A, the bare coupling) | 6 |
| D-TUNED (1/2 only at D = 4) | 13 |
| PORTAL POSIT (D-constant sector ratio) | 0 |
| FORCE-LAW 1/2 (D-constant, via c7) | 0 |
| EXACT CANDIDATE (UNPROMOTED) | 0 |
| CONSISTENT (in band, not 1/2) | 331 |
| MISS | 2212 |

- **The minimal missing premise.** With no dressing, only two premises give 1/2:
  - c0.V2: a0 is the Tangherlini surface gravity of a horizon at L = c / sqrt(G rho), with bare G. kappa(D) = (D-3)/2.
  - c7.V2: the same, with Newton's force-law constant in D dimensions. 1/2 at D = 4 only (0.921 at D = 5).
  Both are KC1's xi = 1 reading. The engine reaches it from the field equations and finds no other route.
- **All 13 D-TUNED hits contain c7.** No hit uses only field-equation couplings (Poisson, Friedmann, Raychaudhuri,
  Lambda, Ricci) without c0 or c7.
- **PREMISE A IS D = 4 SPECIFIC: TRUE.** The force-law coupling c7(D) = 8 pi (D-3) / ((D-2) Omega_{D-2}) is 1 at D = 4,
  8/(3 pi) at D = 5, 9/(4 pi) at 6, 32/(5 pi^2) at 7. "The a0 sector couples through Newton's force constant" equals
  premise A only in four dimensions. Outside D = 4 it carries pi again.
- **NO D-CONSTANT PI-FREE RATIO: TRUE.** Ratios of field-equation couplings do cancel pi, as the doors note says. But
  each is a rational function of D: Poisson / Lambda = (D-3)/(D-2), Raychaudhuri / Friedmann = (D-3)/2, and
  (Lambda / Ricci)^(1/2) = sqrt((D-2)/(2D)). Each equals 1/2 at D = 4 and moves at D = 5 (Lean-certified). So the
  "pi cancels between two sectors" door gives 1/2 only as a D = 4 coincidence, which S3 voids.
- **Numerology guard.** Exact hits at D = 4: 1/4 11, 1/3 12, **1/2 19**, 2/3 8, 3/4 4, 1 20, 3/2 8, 2 15. 1/2 ranks 2nd
  of 8, next to 1, so the grammar shows no special preference for 1/2. With every premise evaluated at D = 5, exact 1/2
  hits fall to 4. 13.7 % of premises land in the band [0.227, 0.607].

## Checks

- Known answers KA1-KA8 all pass: D = 4 couplings (4 pi, 8 pi/3, 4 pi/3, 32 pi, 1); Omega_2 = 4 pi, Omega_3 = 2 pi^2;
  Tangherlini factor 1/2; (c2, V5) = 0.460659 (k03 / KAP32 P3); (c2, V1) = 2.894; (c0, V2) = 1/2; no forbidden
  constant in the script; kappa free of G, c and rho in every premise.
- MT1 (8 pi -> 4 pi): every undressed premise moved by the frozen factor (1/sqrt 2 for field couplings; 1 or 1/2 for
  bare); KA6 still holds, KA4 fails. BITES.
- MT2 (evaluate at D = 5): all 19 premises that hit 1/2 at D = 4 leave the 1/2 set. No D-constant hit exists, so the
  "D-constant ones stay" half of the twin was empty. BITES.

## Limits

- The grammar covers single-step constructions: one coupling, one conversion and at most one ratio dressing. Nested or
  quadratic comparisons (energy-density matching, KAP32's P9 type) are outside it. KAP32 PH4 already shows those need a
  1/(32 pi) in the comparison, which is the target restated.
- Every word holds only inside this grammar. A premise built another way (a non-geometric principle that fixes the
  coupling to G) is not excluded. The engine names what such a principle must deliver: Newton's force constant in a
  form that stays pi-free in every D, or a reason D = 4 is forced.
- Statements that a nonzero power of pi cannot equal a rational rest on Lindemann (1882). They are cited, not
  machine-checked.
- No second prediction (S4) is attempted, because no candidate exists.

## Register

Row K848 (family PS, class free, half 0) is appended to kappa_attempts_register.csv in a separate commit.
