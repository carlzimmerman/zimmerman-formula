# FLK1 Lean result (criteria section 2, F1-F5)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Cold dark energy.

## Word

**FLAT KEY THEOREMS PROVED** (F1, F1b, F2, F2b, F3, F4, F4b, F5 all build; F4b included).
Standard axioms only (propext, Classical.choice, Quot.sound) on all 11 declarations; 0 sorryAx; 0 non-standard
axiom names; 0 errors / warnings in the build log; no sorry, native_decide or axiom declaration in the source; all four
twins exit 1 on the planted claim. `build_flk1.sh` exit 0.

## Declarations (namespace `FLK1`, file `FLK1.lean`, imports `TKS1` + Mathlib Deriv.MeanValue, Deriv.Pow, Deriv.Mul, Deriv.Add, Order.IntermediateValue)

| target | declaration | statement (hypotheses ⟹ conclusion) |
|---|---|---|
| F1 | `convex_point` | m' = m1, m1' = m2 everywhere; m1 a = 0; a < θ1; m a < m θ1 ⟹ ∃ θc, a < θc < θ1, 0 < m2 θc (two mean value theorems, `exists_hasDerivAt_eq_slope`) |
| F1b | `convex_band` | F1's hypotheses + `Continuous m2` ⟹ ∃ p q, a < p < q < θ1, ∀ θ ∈ (p, q), 0 < m2 θ |
| F2 | `band_rate_unbounded` | K, D, Nb > 0, S ≠ 0, 0 < m2 θc ⟹ ∀ M ∃ k, M < sqrt(D ((m2 θc S²/(2K)) k² − Nb)) (from `TKS1.layout_rate_unbounded`) |
| F2b | `band_mode_grows` | same + Nb / l₂ < k² with l₂ = m2 θc S²/(2K) ⟹ with g = sqrt(D (l₂ k² − Nb)): 0 < g and the exponential pair exp(g s), (g/D) exp(g s) solves TKS1's mode system (stated in full; from `TKS1.layout_mode_grows`) |
| F3 | `power_key_deriv` | d/dx (m0 + c x^(2n+2)) = c (2n+2) x^(2n+1) (HasDerivAt, every x) |
| F3 | `power_key_deriv2` | d/dx (c (2n+2) x^(2n+1)) = c (2n+2)(2n+1) x^(2n) (HasDerivAt, every x) |
| F3 | `power_key_flat` | first derivative = 0 at x = 0; second derivative = 0 at x = 0 when 1 ≤ n |
| F3 | `power_key_convex_off_rest` | 0 < c, x ≠ 0 ⟹ 0 < c (2n+2)(2n+1) x^(2n) |
| F4 | `held_zone_crossed_band` | F1's hypotheses; θe continuous on [t1, t2], t1 < t2, θ1 ≤ θe t1, θe t2 ≤ a ⟹ ∃ t, t1 < t < t2, 0 < m2 (θe t) (F1 + `intermediate_value_Icc'`) |
| F4b | `held_zone_time_in_band` | F4's hypotheses + `Continuous m2` ⟹ ∃ t δ, t1 < t < t2, 0 < δ, ∀ s ∈ [t1, t2], abs(s − t) < δ → 0 < m2 (θe s) |
| F5 | `plateau_inert` | D > 0, Nb > 0, m2 θc = 0 ⟹ TKS1's bounded cos/sin pair with w = sqrt(D Nb), stated in full with l₂ = m2 θc S²/(2K) |

## Departures

- All theorems take the key's derivative functions (`m2`, and `m`, `m1` where used) as explicit arguments; F2, F2b,
  F5 take `m2 : ℝ → ℝ` explicitly because the frozen statements name `m2 θc`.
- F2b carries TKS1's own threshold hypothesis `hk : Nb / (m2 θc * S ^ 2 / (2 * K)) < k ^ 2` (the hypothesis of
  `TKS1.layout_mode_grows` at that l₂); its conclusion is TKS1's, with l₂ written out.
- F5 has no hypothesis on K (none is needed: l₂ = 0 for any K, since m2 θc = 0).
- F3 is split into four named theorems (`power_key_deriv`, `power_key_deriv2`, `power_key_flat`,
  `power_key_convex_off_rest`). `power_key_flat` states the vanishing of the derivative expressions at 0; the link
  "these expressions are the derivatives" is `power_key_deriv` / `power_key_deriv2`. The constant m0 does not appear in
  the second-derivative theorems (it drops out at the first derivative). `power_key_deriv`/`deriv2` hold for every c;
  c > 0 is used only in `power_key_convex_off_rest`.
- No statement was weakened.

## Twins (`mutate/`, each imports FLK1; output `flk1_twins.out`)

| twin | planted claim | exit | first error |
|---|---|---|---|
| M1 | F1 with `hrise` removed (attempted via F1, supplying m a < m θ1 by linarith) | 1 | `FLK1_TWIN_M1.lean:13:40: error: linarith failed to find a contradiction` |
| M2 | 0 < c (2n+2)(2n+1) 0^(2n) for 1 ≤ n (attempted via `power_key_convex_off_rest` at x = 0) | 1 | `FLK1_TWIN_M2.lean:13:51: error: unsolved goals` (remaining goal: False, i.e. 0 ≠ 0) |
| M3 | ∃ M ∀ k, rate ≤ M (attempted from F2's witness) | 1 | `FLK1_TWIN_M3.lean:15:2: error: linarith failed to find a contradiction` |
| M4 | F4 concluding 0 < m2 (θe t) for every t ∈ [t1, t2] (attempted from F4) | 1 | `FLK1_TWIN_M4.lean:18:2: error: linarith failed to find a contradiction` |

No twin has an import or name error; none uses sorry.

## Build

```
bash closure_2026_12_10/FLK1_flat_expansion_keys/build_flk1.sh <temp dir>
```
From `fable_independent_2026/lean_2026/`, it calls the lean binary directly with
`LEAN_PATH=<temp dir>:$(lake env printenv LEAN_PATH)`, `LEAN_NUM_THREADS=2`, rebuilding FPC1_A6, DJN1, DJN1_A1, TKS1
and FLK1 from source into the temp dir (`-R <lane dir> -o <temp dir>/<Name>.olean`), then the four twins. Never
`lake build`; lakefile untouched; no ChainCert, no bare Mathlib. Writes `flk1_axioms.out`, `flk1_twins.out`; exits 0
only if FLK1 builds, sorryAx and non-standard axiom counts are 0, and all four twins exit nonzero with no import / name
problem. Final run: exit 0.

## Limits

- F1, F1b, F3, F4, F4b are statements about real functions (calculus: mean value and intermediate value theorems,
  derivatives of powers). They say nothing physical by themselves.
- F2, F2b, F5 are algebra on TKS1's mode system with l₂ = m''(θc) S²/(2K) inserted; they do not derive that mode
  system on a moving background (that rests on the lane's N1 sympy symbol) and they are local, frozen-coefficient,
  classical, weak-field statements.
- F5 says only that on a plateau the key is inert in the mode system; it does not call a zone resting on a plateau
  unstable or stable beyond TKS1's bounded pair.
