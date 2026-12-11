# BHS1 addendum A7 — RESULT: D41 in Lean on the chart; Hilbert the one cited statement

Criteria: `FROZEN_CRITERIA_A7.md` (committed alone first, 3792fd83ae). Carl's decision (2026-12-10). Information only:
adopts nothing, changes no gate word, edits no DRV1 file. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED.

## Verdict

**S18: PROVED MODULO HILBERT (cited, D41 proved).**

The frozen guess was MODULO ONE CITED STATEMENT; that guess failed. All four D41 targets (a)-(d), including the
interchange (d), are Lean theorems:
- module `fable_independent_2026/lean_2026/BHS1/Stationary.lean`, namespace `BHS1.A7`;
- 1094 lines, 65 theorems/lemmas;
- standard axioms only (122/122 axiom lines of `BHS1_Axioms.lean`), zero sorry.

The gravity part enters only through `HilbertIntegrated`. Its locator, given in the docstring and below, is
section-level: equation numbers were not checked (D45).

## Hilbert locator

- D. Hilbert, "Die Grundlagen der Physik (Erste Mitteilung)", Nachr. Ges. Wiss. Goettingen, Math.-Phys. Kl. (1915)
  395-407.
- Textbook statements: Wald, General Relativity (1984), Appendix E.1; Carroll, Spacetime and Geometry (2004),
  section 4.3; Landau and Lifshitz, The Classical Theory of Fields, section 95.
- Statement used: for a compactly supported variation, the first variation of int sqrt(-g)(R - 2 Lam)/(4K) is
  int sqrt(-g)(G_mn + Lam g_mn) delta g^mn/(4K). The boundary divergence of delta R_mn integrates to zero.

## What Lean proves

Admissible variations are `VarOK`:
- smooth (`ContDiff R top`) fields delta-G^ab, delta-T, delta-P_c and delta-lambda on X = R^4;
- every `tsupport` inside one compact K, with K contained in A6's chart domain D6 (r in US, sin theta > 0).

The varied jet at x is j0 x + eps * kj delta x. Each slot of kj takes the matching chart partials of the variation
fields.

| target | theorem | statement |
|---|---|---|
| (a) | `first_var_line` | For any jet with P = dP = 0, det G < 0, Q > 0, and ANY direction k (all slots at once), d/d eps Ldens(j + eps k) at 0 = `Dline`. `Dline` is A6's slot coefficients times k's entries. |
| (b) | `chart_identity` | On D6: D = sum ELg_mn delta-G^mn + sum ELP_c delta-P_c + ELlam delta-lambda + sum_b d_b J_b. The flux is J_b = -gam F'(0) sqrt(-g) g^bc delta-P_c, written explicitly as `Jfl`. The dG, T1 and T2 fluxes vanish on the background. |
| (c) | `div_integral_zero` | int_X d_b J_b = 0, by Mathlib's line-derivative integration by parts (`integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable`). Uses: J_b is C^1 near the support and zero off it. |
| (c) | `matter_first_variation_zero` | int_X D = 0, for W(0) = W'(0) = F(0) = 0. |
| (d) | `action_hasDeriv` | d/d eps int_X L_m(j0 + eps k) at 0 = int_X D, by `hasFDerivAt_integral_of_dominated_loc_of_lip'`. |
| total | `stealth_action_stationary` | The matter action has derivative 0 at eps = 0. Under `HilbertIntegrated`, the gravity first variation is 0 (A5's `sds_einstein`), and the total first variation is 0. |

Supporting lemmas for (d):
- `gi_contDiffOn`: the background inverse metric is C^1 on D6.
- `Jp_cont`: the varied jet is jointly continuous in (eps, x).
- `window`: tube lemma; one eps-window keeps det G < 0 and Q > 0 on all of K.
- `carriers_cont`: the carriers are jointly continuous.
- `lip_bound`: |L_m(eps, x)| <= C |eps| on K, from compact bounds, |sqrt q - 1| <= |q - 1|, and little-o bounds
  on W and F at 0.
- `Phi_cont`: measurability.
- `Phi_off`: off K the density is constant in eps.

Hypotheses on W and F:
- W and F continuous;
- W(0) = W'(0) = 0;
- F(0) = 0, with F differentiable at 0 (F'(0) arbitrary).

This is weaker than the C^1 the criteria allowed (D46). The result holds for every s = +-1, M, Lam, mu_K, gamma_L
(every L*) and K.

## Checks

| check | result |
|---|---|
| `lake build BHS1` | exit 0, 39.9 s; maximum RSS 6.34 GB, peak memory footprint 339 MB (D49) |
| axioms (`bhs1_axioms.out`) | 122/122 `[propext, Classical.choice, Quot.sound]`; zero sorry. A7 entries: first_var_line, chart_identity, div_integral_zero, matter_first_variation_zero, stealth_stationary, window, lip_bound, Phi_cont, action_hasDeriv, stealth_action_stationary |
| MUTATE twin `BHS1_A7_MUTATE.lean` (proofs copied) | exit 1: (M-a) flux +gam fails at `linear_combination`; (M-b) Dline without the dP term fails at `ring` |
| K0 (i) combined line, 3 random rational jets | worst diff 9e-103 |
| K0 (ii) chart identity, s = +-1, 3 points each, bump variations of every field, W(0), F(0) nonzero | worst diff 4e-63 |
| K0 (iii) int D over the box T in [-1,1], r in [4,8], theta in [1/2, 13/5], phi in [-1,1] (M = 1, Lam = 1/100) | int D / int abs(D) = 5e-17 (s = +1), 3e-16 (s = -1) |
| K0 MUTATE | (i) diff up to 0.75, (ii) up to 0.25: K0_FAIL as required; (iii) does not use the Lean formulas and is unchanged |

How K0 computes:
- The independent derivative is a 150-digit complex-step derivative of a separate implementation of the density.
  The symbolic sympy run was too slow (D50).
- K0 (ii)'s right side uses Lean's EL values on the background (ELg = (1/2) sqrt(-g) g (W(0) + gam F(0)), ELP = 0,
  ELlam = 0) and sympy's divergence of J.

Files:
- `bhs1_a7_k0.py`, `.out`, `.err`, `.json`, and the `_MUTATE` versions;
- `bhs1_a7_build.out`, `bhs1_axioms.out`, `bhs1_a7_mutate_lean.out`.

## Departures

D45-D51 in `DEPARTURES.md`:
- D45: locator equation numbers unchecked.
- D46: form of (d); W(0) = F(0) = 0 needed for a finite matter action.
- D47: gravity part only through `dSgrav`.
- D48: MUTATE details.
- D49: memory.
- D50: K0 method and bump regularity.
- D51: build mode (one auto-bound binder fixed).

## Patch

`BHS1_A7_S18_PATCH.md` (NOT APPLIED). The proposed S18 word is PROVED MODULO HILBERT (cited, D41 proved).
