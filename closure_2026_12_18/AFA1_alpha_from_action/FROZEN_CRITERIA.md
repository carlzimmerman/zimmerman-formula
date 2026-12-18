# AFA1 — can an action fix alpha = 1? (frozen criteria)

Written and committed alone, 2026-12-18, before any script, number or output of this lane.
Information only. Adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED unchanged;
footings never pooled.

## Question

KR22 (closure_2026_12_18/KR22_kappa_family_lean) shows kappa = alpha/2, with the thermal scale
a_T = alpha * cH/(2 pi) and a0 = a_T sqrt(3 pi/8); TVP-T is the choice alpha = 1. **Does any
action, or any standard calculation that follows from one, fix alpha = 1 with no free
dimensionless constant and no choice made to hit 1?**

## Routes (all declared now; each gets an alpha)

Type T (a thermal acceleration scale a_T; alpha = a_T / (cH/2 pi)), de Sitter temperature
k_B T_dS = hbar H / (2 pi):

- **T1 Unruh-DeWitt detector** (monopole coupling to a massless scalar, from its action): the
  acceleration whose Unruh temperature equals T_dS, a = 2 pi c k_B T_dS / hbar = cH.
- **T2 Horizon surface gravity** (Euclidean regularity of de Sitter from the Einstein-Hilbert
  action): kappa_g = cH.
- **T3 First Matsubara / KMS frequency**: omega_1 = 2 pi k_B T_dS / hbar = H; a = c omega_1.
- **T4 Deser-Levin crossover**: a detector with acceleration a in de Sitter has
  T = (hbar / 2 pi c k_B) sqrt(a^2 + c^2 H^2); the crossover where the two terms are equal, a = cH.
- **T5 Spectral scales of the free massless thermal field** (vacuum subtracted, from the free
  action): a = c omega*, hbar omega* = x k_B T_dS, so alpha = x:
  T5a Wien peak of the energy spectrum in omega (root of 3(1 - e^-x) = x);
  T5b mean energy per quantum, pi^4 / (30 zeta(3));
  T5c rms wavenumber of the one-point field spectrum, sqrt(<|grad phi|^2>/<phi^2>) = sqrt(2 pi^2/5);
  T5d mean wavenumber weighted by the <phi^2> spectrum, 2 zeta(3)/zeta(2);
  T5e mean wavenumber weighted by the <|grad phi|^2> spectrum, 4 zeta(5)/zeta(4).
- **T6 hbar omega = k_B T** (a = c k_B T / hbar): alpha = 1. **Declared DEFINITIONAL**: it is
  TVP-T itself, not a consequence of an action. It cannot carry the word ALPHA-ONE-DERIVED.

Type D (a route that gives the MOND scale a0 directly; alpha_eq = a0 / (cH/2 pi) / sqrt(3 pi/8),
the alpha that TVP would need to give the same a0):

- **D1 Vacuum-inertia model after Milgrom (1999)**, as written here: inertial force
  F(a) = m [sqrt(a^2 + c^2 H^2) - cH] (inertia from the Deser-Levin temperature excess,
  Newtonian at high a). Deep limit F -> m a^2/(2cH); with F = m g_N, a^2 = 2cH g_N: a0 = 2cH.
- **D2 Verlinde (2017) emergent gravity**: a_M = cH/6 (with H = H_Lambda).

Type C (coupling):

- **C1 the TVP-1 field itself** with its acceleration normalisation A = lambda * (canonical
  field gradient in acceleration units): alpha is proportional to lambda; checked symbolically
  that alpha is not fixed.

## Verdict words (decided by the rules only)

- **ALPHA-ONE-DERIVED** if any route of type T (T6 excluded) or D gives |alpha - 1| < 1e-9.
- **ALPHA-IS-A-CHOICE** otherwise. Then the result lists the nearest routes with their offsets
  from 1, and states that TVP-T is a normalisation choice not fixed by any route tested.

## Checks (normal run must pass all; exit 1 on any failure)

- Z0 T5 closed forms reproduced by direct numerical integration of the Bose spectra (< 1e-9).
- Z1 T1-T4 each give alpha = 2 pi to 1e-12 (computed from the stated formulas, not typed in).
- Z2 D1 deep-limit coefficient from the series of F(a) (sympy), a0 = 2cH; D2 alpha_eq from cH/6.
- Z3 C1: alpha depends on lambda (symbolic derivative non-zero).
- Z4 every alpha finite; the table complete (13 routes).
- Z5 verdict from the rule only; T6 carries the DEFINITIONAL flag and is excluded.
- Z6 wording: if ALPHA-IS-A-CHOICE, the output states that alpha = 1 is TVP-T's choice and that
  no gate word moves.

## Lean

`AFA1.lean`: the closed-form alphas and their non-equality to 1 where the proof is algebraic
(2 pi != 1; D1 alpha_eq^2 = 128 pi/3; D2 alpha_eq^2 = 8 pi/27, equal to 1 iff pi = 27/8;
T5c alpha^2 = 2 pi^2/5, equal to 1 iff pi^2 = 5/2), with a false twin `AFA1_MUTATE.lean`.
The zeta-function routes (T5a, b, d, e) are numerical only, stated as such.

## Declared MUTATE (KAPPA_AFA1_MUTATE=1)

T6 relabelled as a dynamical route. Expected: the word becomes ALPHA-ONE-DERIVED; Z5 and Z6 fail
as declared; exit 1.

## Files

`FROZEN_CRITERIA.md` (this, committed alone), `afa1_alpha_routes.py`, `afa1_alpha_routes.out`,
`afa1_alpha_routes_MUTATE.out`, `afa1_results.json`, `afa1_results_MUTATE.json`, `AFA1.lean`,
`AFA1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt`, `AFA1_RESULT.md`.
