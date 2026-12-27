# CNG1 result — every single-scalar, Lorentz-invariant realisation of the law is superluminal; under the Adams et al. criterion none has a UV completion with an analytic S-matrix, perturbative string theory included

Lane `closure_2026_12_19/CNG1_conditional_nogo_scalar`. Charter `FROZEN_CRITERIA.md`
committed alone first (local `2f3d7b4404`). Information only; adopts nothing; **no gate word
moves; frozen v3s κ = 1/2 FITTED; footings never pooled; no existing/tracked file edited.**

## Verdict: `CNG1-CONDITIONAL-NOGO`

> **Theorem (Lean, `conditional_nogo`).** Let a theory be one real scalar with a local,
> Lorentz-invariant, first-derivative Lagrangian F(Y), F'(Y) = μ(√Y/a0) (class S), where μ is
> any positive, differentiable function with the two MOND limits. Then its fluctuations
> propagate faster than light along the field somewhere. **If** superluminality around a
> background rules out a UV completion with an analytic S-matrix (premise P-AADNR, Adams,
> Arkani-Hamed, Dubovsky, Nicolis & Rattazzi, JHEP 10 (2006) 014), **then** no theory in
> class S has such a completion. By that paper's own scope this includes local QFT and
> perturbative string theory.

The mathematics holds for **every** admissible μ, not for chosen examples. The premise is a
hypothesis of the Lean theorem, not an axiom. `#print axioms` shows only `propext`,
`Classical.choice`, `Quot.sound`.

## What was proved

| claim | statement | where |
|---|---|---|
| C1 | From L = −F(Y), fluctuations obey F'ω² = F'k² + 2F''(∇φ₀·k)². c⊥² = 1, c∥² = 1 + 2YF''/F' = 1 + xμ'/μ | sympy from the Lagrangian; chain rule in Lean `chain_rule_ratio` |
| C2 | c∥² > 1 wherever μ' > 0 | Lean `superluminal_of_increasing` |
| C3 | every μ with μ(x)/x → 1 (x → 0⁺) and μ → 1 (x → ∞) has some ξ > 0 with μ'(ξ) > 0 (mean value theorem), so c∥²(ξ) > 1 | Lean `every_mond_mu_increases`, arbitrary μ |
| C4 | μ = x gives c∥² = 2 exactly. Numerically c∥² → 2 deep, → 1 Newtonian, never below 1, for the simple, standard and McGaugh RAR forms | Lean `deep_speed_two`; script |
| C5 | the (∂φ)⁴ coefficient of −F(−s) is −F''(0)/2, and F'' > 0 exactly where μ increases. The MOND sign is the "wrong" sign of the Adams et al. positivity bound | script |

Script `cng1_conditional_nogo.py`: **7/7**, exit 0. MUTATE (μ = 1/(1+x), decreasing): max
c∥² = 0.999, bite line fails, word flips to CNG1-ESCAPE, exit 1. Lean `ConditionalNoGo.lean`:
**6 theorems**, `lake env lean` exit 0. `ConditionalNoGo_MUTATE.lean` (speed² = 1; the no-go
without the premise; simple μ subluminal): 3 errors, exit 1. The no-go **cannot** be proved
without P-AADNR, and the mutation certifies that too.

## The premise, and the case against it (equal weight)

P-AADNR is a respected criterion, not a theorem. Against it:

- **QED in curved spacetime** has superluminal low-energy photons (Drummond & Hathrell, PRD
  22 (1980) 343), yet QED is causal. The UV dispersion restores it (Hollowood & Shore, NPB 795
  (2008) 138).
- **k-essence** superluminality need not create causal paradoxes (Babichev, Mukhanov & Vikman,
  JHEP 02 (2008) 101).
- **Non-analyticity.** The positivity derivation expands around the trivial vacuum. Class S's
  F ∝ Y^{3/2} near Y = 0 is non-analytic there (VMX1 T2a). So only the
  superluminality-around-backgrounds form applies, not the dispersion-relation form.

## Escapes: not covered by the theorem

Lorentz-violating realisations (TeVeS, aether, preferred frame); media and condensates
(Berezhiani–Khoury superfluid, VMX1 T3); multi-field and bimetric theories (BIMOND);
higher-derivative / Galileon realisations; non-local kernels (NONLOCAL1).

## How to state it

Allowed: "No single Lorentz-invariant scalar field can realise the law without superluminal
propagation. Under the Adams et al. (2006) criterion, such a theory has no UV completion with
an analytic S-matrix, including perturbative string theory. Lean-certified for every MOND
interpolating function, with the criterion as an explicit premise."

Not allowed: "string theory is excluded", or any form that drops the premise or the escapes.
Together with VMX1 (data read as a medium), the record's consistent position is that if the
law holds, it is a medium or Lorentz-violating effect. That is the route the criterion
leaves open.

## Files

`FROZEN_CRITERIA.md`, `cng1_conditional_nogo.py`, `cng1_conditional_nogo.out`,
`cng1_conditional_nogo_MUTATE.out`, `cng1_results.json`, `cng1_results_MUTATE.json`,
`ConditionalNoGo.lean`, `ConditionalNoGo_build.out`, `ConditionalNoGo_axioms.out`,
`ConditionalNoGo_MUTATE.lean`, `ConditionalNoGo_MUTATE_build.out`, `CNG1_RESULT.md`.

## Correction (2026-12-19, version 1.1)

See `CORRECTION_v1_1.md`. The superluminality of single-scalar (AQUAL/RAQUAL) MOND is a known result (Bekenstein & Milgrom 1984; Bekenstein 2004; Bruneton & Esposito-Farese 2007, who derive c_s^2 = f'/(2sf''+f')). CNG1's own contribution is the Lean certificate, the conditional link to the Adams et al. criterion, and the escapes. Republished as version 1.1 with credit and a correction section.

## Correction (2026-12-27)

The formula c_s^2 = f'/(2sf''+f') quoted above from Bruneton and Esposito-Farese belongs to a **time-like** background. For the static gradient of a galaxy the speed along the field is its reciprocal form, 1 + 2Y F''/F' (checked again
symbolically from the Lagrangian). What that paper gives for the static case is the condition: the waves are superluminal where f'' > 0. The static formula of this lane is derived here, and it is right.
