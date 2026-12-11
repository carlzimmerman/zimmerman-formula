# EGR1 Lean result (section 2 of FROZEN_CRITERIA.md)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

## Word

**REGULATOR THEOREMS PROVED.** E1 to E10 all build, E8 included. Standard axioms only (propext, Classical.choice,
Quot.sound) on all 20 theorems. 0 sorryAx, no `sorry`, no `native_decide`, no new axioms. The build log has
0 errors and 0 warnings. All four twins fail as planted (exit 1, one error each). `bash build_egr1.sh <tmp>` exits 0.

`EGR1.lean` imports only Mathlib modules (ExpDeriv, Sqrt, Calculus.MeanValue, IteratedDeriv.Defs, Complex.Basic).
It imports no record file, never ChainCert, never bare Mathlib.

## Definitions (plain, in the statements)

`Neff Nb l2 c k = Nb - l2 k^2 + c k^4`, `Jf K m W2 k = k^2 (W2 - K)/W2 - m`, `Af K m W2 k = m/K + k^2/W2`,
`G K m W2 Nb l2 c k = -(Neff) * Jf / Af`.

## Declarations

| Target | Lean name | Statement (hypotheses ⟹ conclusion) |
|---|---|---|
| E1 | `dispersion_from_linear_relations` | any field F, i with i*i = -1; K, W2, k ≠ 0; the six linear relations ⟹ σ² (m/K + k²/W2) dth = -(Nb - l2 k² + c k⁴)(k²(W2-K)/W2 - m) dth |
| E1 (ℂ) | `dispersion_complex` | the same over ℂ with real K, m, W2, Nb, l2, c, k coerced and i = Complex.I |
| E2 | `mode_pair_grows` | 0 < G, Jf ≠ 0, Af ≠ 0, k ≠ 0; g = √G, th = exp(g s), n = -(A k² g/J) exp(g s) ⟹ HasDerivAt th (-(J/(A k²)) n t) t ∧ HasDerivAt n (k² Neff th t) t |
| E3 | `reg_bounded_law_on` | 0<K, 0<m, K<W2, 0≤Nb, 0≤l2, 0<c ⟹ ∃ B, ∀ k, G ≤ B |
| E4 | `reg_unbounded_law_off` | 0<K, 0<m, 0<c ⟹ ∀ M, ∃ k, M < G K m K Nb l2 c k |
| E5 | `neg_reg_unbounded_law_on` | 0<K, 0<m, K<W2, c<0 ⟹ ∀ M, ∃ k, M < G |
| E6 | `no_coefficient_sign_works` | 0<K, 0<m, 0<l2 ⟹ (0<c → unbounded at W2 = K) ∧ (c<0 → ∀ W2>K, unbounded) ∧ (c=0 → ∀ W2>K, unbounded) |
| E6 helper | `zero_reg_unbounded_law_on` | 0<K, 0<m, K<W2, 0<l2 ⟹ ∀ M, ∃ k, M < G K m W2 Nb l2 0 k (the unregulated band) |
| E7 | `law_keyed_bounded_uniform` | 0<K, 0<m, 0<lam, 0≤Nb, 0≤l2, 0≤Dmax ⟹ ∀ D ∈ [0, Dmax], ∀ k, G K m (K+D) Nb l2 (lam D) k ≤ max(l2²/(4 lam), K Nb + lam m² (K+Dmax)²) |
| E7 core | `law_keyed_core` | the same inequality in x = k² ≥ 0 |
| E8 | `quadratic_keyed_unbounded` | 0<K, 0<m, 0<lam, 0<l2, 0≤Nb, 0<Dmax ⟹ ∀ M, ∃ D k, 0<D ∧ D≤Dmax ∧ M < G K m (K+D) Nb l2 (lam D²) k |
| E9 | `regulator_inert_on_uniform_expansion` | c f : ℝ → ℝ, f ≡ 0 ⟹ iteratedDeriv 3 (c f) ≡ 0 ∧ -(c/2) f² ≡ 0 ∧ -c f η ≡ 0 |
| E10 | `mode_energy_conserved` | th' = -a n, n' = b th (HasDerivAt, all t) ⟹ a n(t)² + b th(t)² = a n(0)² + b th(0)² |
| E10 | `mode_bounded_of_positive` | the same and 0<a, 0<b ⟹ th(t)² ≤ (a n(0)² + b th(0)²)/b |
| E10 (inst.) | `mode_energy_conserved_modes` | E10 with a = J/(A k²), b = k² Neff |
| helpers | `G_eq_x`, `G_law_keyed_eq`, `law_off_core`, `law_on_core`, `neg_quad_lower` | G rewritten in x = k², and the explicit-threshold steps behind E4, E5 and E6 |

The proofs of E4, E5, E6 and E8 are constructive. Each picks an explicit x = k² (or an explicit D and x)
from M and the parameters, for example x = l2/(2 lam D²) with D a minimum of six explicit positive numbers in E8.

## Departures

1. E1 is stated over any field with an element i, i*i = -1. It is also instantiated over ℂ as `dispersion_complex`.
   Both forms are allowed by the criteria.
2. E2 introduces g, th and n with `let` inside the statement. The derivative of th is written
   `-(Jf/(Af * k^2)) * n t`, the same quantity as -(J/(A k²)) n.
3. E3's witness is E7's bound with lam = c/(W2 - K) and Dmax = W2 - K, so
   B = `max (l2^2 / (4 * (c / (W2 - K)))) (K * Nb + c / (W2 - K) * m^2 * W2^2)`, which is
   max(l2² (W2-K)/(4c), K Nb + c m² W2²/(W2-K)).
4. E7 is proved with exactly the frozen bound. The hypothesis 0 ≤ Dmax is kept as in the criteria but is not
   used (it follows from 0 ≤ D ≤ Dmax). It is named `_hDmax` so the build has no warning.
5. E4 and E5 need no sign hypotheses on Nb or l2, so they are stronger than the frozen text.
   E6 needs none on Nb.
6. E6's c = 0 branch goes through the separate theorem `zero_reg_unbounded_law_on`.
7. E10 is stated for general constants a, b. The instantiation with J/(A k²) and k² Neff is a separate
   corollary.

There is no weakening. Every frozen target is proved as stated or in a stronger form.

## Twins (each imports EGR1 and attempts the claim from the proven theorem)

| Twin | Planted claim | Exit | First error (only error in the log) |
|---|---|---|---|
| M1 | E3's conclusion at W2 = K | 1 | `EGR1_TWIN_M1.lean:13:45: error: linarith failed to find a contradiction` (the step K < K) |
| M2 | E4's conclusion at W2 > K | 1 | `EGR1_TWIN_M2.lean:13:26: error: linarith failed to find a contradiction` (the step W2 = K) |
| M3 | E7's bound with lam D² in place of lam D | 1 | `EGR1_TWIN_M3.lean:17:40: error: unsolved goals` (the step lam D² = lam D by ring) |
| M4 | E5's conclusion for c > 0 | 1 | `EGR1_TWIN_M4.lean:13:55: error: linarith failed to find a contradiction` (the step c < 0) |

None of the four has an import or name error. Each planted claim is false by a proven theorem:
M1 by E4, M2 and M4 by E3, M3 by E8.

## Build

From the repository root: `bash closure_2026_12_10/EGR1_expansion_gradient_regulator/build_egr1.sh <tmp dir>`.

The script calls the lean binary directly, from `fable_independent_2026/lean_2026`, with:
`LEAN_NUM_THREADS=2 LEAN_PATH=<tmp>:$(lake env printenv LEAN_PATH) lean -R <lane> -o <tmp>/EGR1.olean <lane>/EGR1.lean`.
It then compiles the four twins against `<tmp>`. It never runs `lake build` and does not touch lakefile.toml.

Outputs: `egr1_axioms.out` and `egr1_twins.out`. Final run: exit 0.

## Limits

- These theorems are algebra on the mode system and real analysis of the rate function G. They do not derive the
  mode system, which rests on the numbers lane's sympy step (N1). E1 starts from the six linear relations.
- Everything is linear, with frozen coefficients, a static uniform background, classical physics, a Newtonian
  weak field, in 1+1 dimensions.
- E7 bounds the frozen-root rate only. Growth with coefficients that vary in space is the quadratic-energy test of
  N3 (i), which is not done here.
- E8 shows that a coefficient quadratic in D loses the uniform bound as D -> 0+. It says nothing about the kink of
  the law-keyed coefficient at P = 0.
- "Proved" means proved in Lean under these definitions. It does not mean adopted or derived.
