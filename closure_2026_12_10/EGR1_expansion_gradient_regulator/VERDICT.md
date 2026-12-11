# EGR1 verdict: a regulator on the gradient of the clock's expansion

2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; not theory closed. Cold dark energy. Footings canonical / alt never pooled.
Criteria `FROZEN_CRITERIA.md` (committed alone before any script or Lean file). No addendum.

## Words

| word | value |
|---|---|
| Lean | **REGULATOR THEOREMS PROVED** (E1 to E10, the optional E8 included; 20 theorems, standard axioms, 0 sorryAx, four twins fail as planted) |
| constant coefficient | **CONSTANT REGULATOR: MEAN ELLIPTIC** on both footings |
| law-keyed coefficient | **LAW-KEYED REGULATOR: BAND REMOVED (linear, static layout)** on both footings |
| lane | **NOT EVALUABLE** (the known answer KA3 fails for a coefficient that depends on P; see below) |
| one-line limit | The law-keyed form removes the band only on static layouts: on a background whose expansion has a non-uniform gradient its short-wave symbol turns elliptic above a threshold that goes to zero at the law's edge (sympy, two routes, not gated). |

## Findings

1. **The lead's section 1 holds on a static uniform background (sympy, 17 of 17).** With
   L_reg = L - (1/2) c(P) theta_xxx^2 the P equation gains -(1/2) c'(P) theta_xxx^2, the clock's equation gains
   + d_x^3 (c theta_xxx), and the charge law is N_t + (N v)_x = -d_x d_x [m' S^2/(2K)] - d_x^3 (c theta_xxx), sign as
   frozen. On a static uniform frozen background the determinant is -4 K W'' k^2 m^5 (sigma^2 A + N_eff J) exactly,
   A = m/K + k^2/W'', J = k^2 (W'' - K)/W'' - m, N_eff = Nbar - l_2 k^2 + c k^4. Every added term vanishes
   identically on uniform expansion (KA1a; Lean E9).
2. **No constant coefficient works (Lean E3 to E6; gate G-MEAN, both footings).** With c > 0 the rate is bounded
   wherever the law is on (E3) and unbounded wherever it is off (E4): the mean, where W'' = K, becomes of elliptic
   type with s^2 = K m c. With c < 0 it is the reverse (E5), and c = 0 is FLK1's band (E6). On the mean with
   c = l2_ref (1 kpc)^2, full determinant, largest real part per Gyr at wavelengths 1 / 0.5 / 0.25 kpc:

   | | z 0 | z 2 |
   |---|---|---|
   | canonical | 12.33 / 24.86 / 49.92 | 104.97 / 210.56 / 421.75 |
   | alt | 12.73 / 25.66 / 51.52 | 114.26 / 229.14 / 458.89 |

   Ratios per halving 2.003 to 2.016; each within 1.6 % of sqrt(K m c k^4/(m + k^2)). With c = 0 or c reversed the
   mean has no growing root (-0.18 to -0.62 per Gyr). Trade-off (information): the zone's cap and the mean's rate
   at 1 kpc multiply to about 1.1e4 per Gyr^2 at z 0 and 9.3e4 at z 2 whatever the regulator length, so no
   constant coefficient keeps both near the free-fall rate.
3. **A coefficient proportional to the law's own strength bounds the rate on static layouts (Lean E7; KA5;
   gate G-GLOBAL, both footings).** With c = lam (W'' - K), for every strength of the law between zero and any
   cap and every wavenumber, the rate squared is at most max(l_2^2/(4 lam), K Nbar + lam m^2 (K + Dmax)^2) (E7; on
   the k grid the largest ratio to the bound is 0.9903 over 108 checks). On the held layout of 6e10 Msun
   (TKS1's quadratic key, 2 to 60 kpc, symmetric global eigenproblem), growth rate per Gyr at n = 100 / 200 / 400:

   | run | canonical | alt |
   |---|---|---|
   | c = 0 | 62551 / 1.445e5 / 3.170e5 (ratios 2.31, 2.19) | 59775 / 1.374e5 / 3.007e5 |
   | f = 1e-4 | 293.23 / 293.26 / 293.27 (bound 676 to 697) | 216.7 at every n (bound 520 to 535) |
   | f = 0.01, 1, 100 | no negative eigenvalue (smallest 1.27e5 / 1.45e7 / 1.45e9) | none (2.42e5 / 2.62e7 / 2.62e9) |

   The c = 0 row reproduces TKS1's operator to 0.08 % (KA4). A coefficient proportional to (W'' - K)^2 loses the
   bound as the law switches off (Lean E8; mutation (c): 15.09, 18.13, 57.56, 182.0 per Gyr as the strength is
   lowered by hand, against 15.09 throughout for the linear form). The mode energy is conserved and positive
   where J and N_eff are (Lean E10), and the real part a frozen root takes from the gradient of c is exactly the
   lead's estimate +-(3/2) sqrt(D c) c_x/c times k: transport of amplitude, not growth, on a layout at rest.
4. **The finding that stops the lane: on a moving background the law-keyed form is elliptic again (sympy, two
   independent routes, NOT gated).** When c depends on P, the leading coefficient of the short-wave symbol is

       omega^2 = -(W'' - K) c + (c'^2 - c c''/2) theta_xxx^2,        sigma = omega k^2,

   so it is not free of background derivatives. It comes from the P equation's c'(P) theta_xxx^2: the energy
   W(P) - K P^2/2 + c(P) theta_xxx^2/2 must be jointly convex in (P, theta_xxx), and it is not once the
   expansion's gradient is large. For c = lam (W'' - K) on the record's W, with u = K|P|/a0:

       omega^2 > 0   exactly when   theta_xxx^2 > a0^2 u^2 (2 - u)^2 (1 - u)^2 / (K^2 lam (3u^2 - 6u + 4)).

   The threshold goes to zero at the law's edge (u -> 0, where it is |P|/sqrt(lam)) and again at high
   acceleration (u -> 1). At the reference row (6e10 Msun, r = 10 kpc) it is 0.271 / 0.218 H0 per kpc at
   f = 0.01, 0.0271 / 0.0218 at f = 1 and 0.00271 / 0.00218 at f = 100 (canonical / alt). Static layouts and the
   mean have theta_xxx = 0, which is why no frozen gate sees it; a zone whose expansion varies in space does.
   Routes: the numbers agent's full linearisation with every background derivative its own symbol
   (`egr1_sympy.out`), and the lead's second variation of the Lagrangian on the lock with frozen coefficients
   (`egr1_posthoc_flagcheck.py`, written after the numbers; difference from the agent's formula: zero).
5. **Hand argument, lead's, not in Lean and not gated: no P-dependent coefficient avoids the term.** By finding 2
   the coefficient must vanish where the law is off (P = 0) and be positive where it is on. Since
   (1/c)'' = (2 c'^2 - c c'')/c^3, the term's coefficient is non-positive on an interval next to P = 0 only if 1/c
   is concave there; a positive concave function on an interval is bounded near its end, but 1/c diverges at
   P = 0. So every twice-differentiable c(P) of the required kind has points where a large enough expansion
   gradient makes the symbol elliptic. In this class the regulator trades FLK1's band in the expansion for a
   band in the expansion's gradient.

## Why the lane word is NOT EVALUABLE

The criteria open N1 with "general smooth m, W and c(P)" and then state, as known answer KA3, that the leading
behaviour on a moving background contains no background-derivative symbol. For constant c that is true (KA3a,
KA3b pass). For c(P) it is false (finding 4). The numbers agent graded KA3 at constant c and flagged the rest;
the lead applies the criteria's own rule (NOT EVALUABLE if a known answer fails) to the lane word. The error was
the lead's: section 1 and KA3 were written expecting no such term. The three line words stand, because each
line's frozen conditions are met: the constant line uses KA3 only at constant c, and the law-keyed line rests on
E7, KA5 and G-GLOBAL, none of which uses KA3. On the lenient reading the lane word would have been "REGULATOR
FOUND IN ONE FORM ONLY"; it is not used, since by finding 4 the form found is healthy only on static layouts.

## What this says about the one-stiffness problem

- The simplest repair of FLK1's band, a higher-gradient term in the clock's expansion, does not rescue expansion
  keys in the class tested: a constant coefficient moves the elliptic type to the mean (proved), and a coefficient
  tied to the law removes it on static layouts (proved, linear) but brings it back wherever the expansion's
  gradient passes a threshold that vanishes at the law's edge (sympy; finding 5 is a hand argument).
- This is not a no-go theorem for c(P): nothing about findings 4 and 5 is in Lean, no zone with a non-uniform
  expansion was evolved, and coefficients depending on other fields were not looked at.
- Unchanged: the seam theorem `one_stiffness_seam`, the spine word, rule 6 as an input, G11a FAILS, the card.

## Independent checks by the lead

- Lean: `bash build_egr1.sh <temp dir>` re-run, exit 0; 20 axiom lines, all [propext, Classical.choice,
  Quot.sound]; 0 sorryAx; twins 4 of 4 exit 1 on the planted claim; outputs identical to the agent's; EGR1.lean
  imports five Mathlib modules and no record file; no sorry, native_decide or axiom in the sources.
- Numbers: `egr1_sympy.py`, `egr1.py`, `egr1.py --mutate` re-run, exit 0 / 0 / 0; all five outputs byte-identical to
  the agent's; the Lean outputs untouched by the numbers run.
- The lead's scratch before freezing (criteria section 6) agrees with the graded numbers row by row.
- Finding 4 re-derived by a different method (above).

## Departures

- D1 (numbers): KA2 sets the kinematic expansion of the background to zero (a velocity gradient, covered by "no
  gradients"); with it kept the determinant gains a subleading term, printed. Chosen after a first run in which
  KA2 failed with it kept (`run_egr1.txt`).
- D2 (numbers, then lead): KA3 graded at constant c; for c(P) it fails; the lane word follows the stricter reading.
- D3 (numbers): on the mean the gated choice sets every background-derivative symbol to zero; adding the mean's
  own time derivatives changes the rates by at most 4e-6 per Gyr.
- D4 (numbers): N4's window of lam as worded is always empty; read as each term separately below K Nbar.
- D5 (Lean): seven listed in `LEAN_RESULT.md`; none weakens a target (E4, E5, E6 are stronger than frozen).
- D6 (lead): `egr1_posthoc_flagcheck.py` and its output were added after the numbers; they are not a gate.
- `egr1_sympy.py` re-runs itself with a fixed hash seed so that printed term order is reproducible.

## Limits

- As frozen: linear, classical, Newtonian weak field, 1+1; the Lean theorems are algebra on the mode system and
  real analysis of the rate function, and the mode system rests on N1. N3 (i) is planar, one layout, one key.
- The law-keyed coefficient has a kink at P = 0, so the P equation is set-valued there when theta_xxx != 0
  (c'(0+-) = +-2 K^2 lam/a0): flagged, not resolved. Its regulator length sqrt(c/l_2) is 85 / 855 / 8552 kpc at
  f = 0.01 / 1 / 100, far larger than the zone.
- No data handle; nothing adopted; a regulator "found" would have been a postulate with a new constant.
- Not done: evolving a zone through the crossing; whether a held zone forms; a covariant form; nonlinear health.

## Files

`FROZEN_CRITERIA.md`; Lean: `EGR1.lean`, `mutate/EGR1_TWIN_M1.lean` to `M4`, `build_egr1.sh`, `egr1_axioms.out`,
`egr1_twins.out`, `LEAN_RESULT.md`; numbers: `egr1_sympy.py`, `egr1_sympy.out`, `egr1.py`, `egr1.out`, `egr1.json`,
`egr1_num_MUTATE.out`, `egr1_num_MUTATE.json`, `run_egr1.txt`, `NUM_RESULT.md`; lead: `egr1_posthoc_flagcheck.py`,
`egr1_posthoc_flagcheck.out`, this file.
