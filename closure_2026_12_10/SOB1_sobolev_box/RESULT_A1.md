# SOB1 addendum A1 result: Dirichlet sine completeness on the box; `test_mem_H10` PROVED

Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A1.md` (committed alone before any A1 Lean, 10646a198e).
Information only: adopts nothing, changes no gate word, edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and
L* stay FITTED.

## Verdict

- **A1-T1 to A1-T4: all PROVED.** Lean, zero sorry, standard axioms only (25/25 in `sob1_a1_axioms.out`).
  - T1 `SOB1.Box.sigma_complete`: on any box in R^d, a function in L^2(Q) that is orthogonal to every raw
    trigonometric mode of a fixed type sigma (sine or cosine in each coordinate, all indices, constant included) is 0.
  - T2 `SOB1.Box.phiB` (the Dirichlet sine modes phi_k) and `SOB1.Box.chiB i` (for each i: cosine in coordinate i
    with the constant included, sines elsewhere) are Hilbert bases of L^2(Q).
  - T3 `SOB1.Box.test_mem_H10 : B.TestMemH10`, unconditional. Every ELV1 test function eta (C^1, compact support in
    Q) is U b, and grad eta is Grad b, for one b in SOB1's H^1_0(Q).
  - T4 `SOB1.Box.aqual_stationary_ELV1'` and `aqual_strong_ELV1'`: SOB1's T10 with the `TestMemH10` hypothesis removed.
- **S2b CONTINUUM ON BOXES: PROVED.** This is the frozen word (criteria section 4). On every box, form B's AQUAL
  functional has exactly one minimiser in H^1_0(Q), and the minimiser satisfies the weak Euler-Lagrange equation. If
  that minimiser has a C^1 representative, it is ELV1-stationary on Q with no further hypothesis. If it has a C^2
  representative, div(mu(|grad phi|/a0) grad phi) = 4 pi G rho holds at every point of Q.
- **Regularity is not proved and is outside the word.** It is named as one hypothesis (below).
- **Row S2b**: in the spine's main table the word becomes PROVED (PARTIAL: regularity; non-box domains). In A9's final
  table the row stays **OPEN**, because A9's PROVED needs every hypothesis to be a named postulate or the step's whole
  scope, and the regularity hypothesis is neither. Counts are unchanged: 26 PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN.
  The residual narrows from "continuum existence and regularity" to "regularity, and domains other than boxes (R^3
  included)". `SOB1_SPINE_PATCH.md`, section A1, is for DRV1 to apply; it is not applied here.
- **MUTATE: AS PREDICTED** (`sob1_a1_mutate.out`). Controls exit 0. M-K (constant dropped) and M-W (weight dropped)
  exit 1. The library proves M-K's mutated statement false (`SOB1.Box.mk_witness`).

## Route (as frozen, R1-R5)

The brief proposed a 1-D odd extension with Mathlib's `fourierBasis` on AddCircle(2L), then a 3-D tensor step. The
criteria replaced it, before any Lean, with a real route that works in every dimension at once:
1. **Stone-Weierstrass** (`M_dense`). M is the set of continuous functions on the closed box that multiply the span
   S_sigma of the integer-index modes into itself. It is a subalgebra, and it contains every cos(pi x_i/L_i): by
   product to sum, cos a * T(k a) = (T((k+1) a) + T((k-1) a))/2 (`cos_mul_T`, `gen_mul_mode`). Those cosines
   separate points, because cos is injective on [0, pi] (`M_separates`). So M is dense in C(closed box).
2. **Sine weight** (the odd extension's job). The weight w_sigma (sin(pi x_j/L_j) on the sine coordinates, 1 on the
   others) is itself a mode, so it lies in S_sigma. The functional l(a) = int a(clamp x) f(x) is continuous (bound
   ||f||_1 ||a||_sup) and vanishes on S_sigma. Hence int a w_sigma f = 0 for every continuous a
   (`ell_weight_zero`).
3. **Smooth tests**. Mathlib's `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero` gives w_sigma f = 0 a.e. on Q.
   Since w_sigma > 0 on Q (`wgt_pos`), f = 0 (`sigma_complete`). Integer indices reduce to natural ones up to sign
   (`modeZ_eq`). Natural-index modes with a zero sine index vanish (`rawMode_zero`).
4. **Bases**. `HilbertBasis.mkOfOrthogonalEqBot`, with orthonormality from SOB1's T1 for phi and the new `chi_inner`
   (1-D `c0f_c0f`, which includes the constant 1/sqrt(L)) for chi.
5. **Integration by parts and Parseval**. `chi_ibp` (from ELV1 `ibpU`, field J = chi in slot i, 0 elsewhere) gives
   <chi^(i)_{emb_i k}, d_i eta> = ck(k,i) c_k (`pdi_chi_emb`) and 0 when m_i = 0 (`pdi_chi_zero`). Parseval in
   chi^(i), reindexed by the injective emb_i and summed over i, gives ||grad eta||^2 = sum_k lambda_k c_k^2
   = sum b_k^2 (so b is in l^2). The gradient modes are ck * chi (`dphi_eq`), so <e_k, grad eta> = b_k. Then
   <grad eta, Grad b> = ||Grad b||^2 = ||grad eta||^2, which forces Grad b = grad eta. Expansion in phiB gives U b = eta.

## Regularity: the named hypothesis (not proved, not claimed)

T4 uses exactly one regularity hypothesis, already in SOB1's T10:

> **(R-C1)** the minimiser a has a C^1 representative: there is phi in C^1(R^d) with Grad a = grad phi a.e. on Q
> (C^2 for the pointwise form).

What is known, stated without proof here:
- The flux is A(w) = mu(|w|/a0) w, with g(t) = t mu(t) = t^2/(1+t) (a0 = 1). It satisfies 1 <= t g'(t)/g(t)
  = (t + 2)/(t + 1) <= 2, which is the structure condition of Lieberman's interior C^{1,alpha} theory for
  equations div A(grad u) = f with f bounded (G. M. Lieberman, Comm. PDE 16 (1991)). The expected statement is
  **interior C^{1,alpha}_loc regularity of the minimiser for rho in L^infinity**. It is not in Mathlib, and it is not
  proved here.
- That gives C^1 on compact subsets of Q, not on all of R^d. Two further steps would also be needed: a localised T4
  on sub-boxes U' whose closure lies in Q (a cutoff extension of phi to R^d), and the passage from L^2 to bounded
  rho. Neither is written.
- C^2 is not the general statement. ELV1 N4 (on record) shows that a C^2 stationary field has no null where rho > 0,
  so the pointwise form `aqual_strong_ELV1'` applies only where the solution happens to be C^2.

## Library additions (fable_independent_2026/lean_2026/SOB1)

| module | lines | theorems | content |
|---|---|---|---|
| `Complete.lean` | 342 | 28 | T, raw / integer modes, clamp, generators, S_sigma, M, separation, density, functional, `sigma_complete` |
| `Bases.lean` | 258 | 24 | c0f, `phi_complete`, `phiB`, chiF / chi, `chi_inner`, `chi_complete`, `chiB`, `mk_witness` |
| `TestMem.lean` | 341 | 22 | `pdi_line`, `pdi_prod`, chi derivatives, `emb`, `dphi_eq`, `chi_ibp`, `Grad_coeff`, `test_mem_H10`, T4 |

There are 74 new theorems and 941 new lines. `SOB1.lean` imports the three modules. SOB1 has no other change; the
earlier modules are untouched.

## Hygiene

- Build: `LEAN_NUM_THREADS=2 lake build SOB1`, with A1 modules and root rebuilt from scratch, completed in 25.9 s
  with peak RSS 3.06 GB (`sob1_a1_build.out`). Warnings are deprecation and linter messages only.
- `#print axioms`: 25/25 cited declarations use [propext, Classical.choice, Quot.sound] (`sob1_a1_axioms.out`).
  `sorry` count in the three modules is 0. ChainCert is not imported.
- MUTATE (`sob1_a1_mutate.py` / `.out`):
  - M-K: `sigma_complete` with the hypothesis only for indices >= 1 in every cosine coordinate. The mutant fails at
    the density step's call. `mk_witness` proves the mutated statement false: the constant is nonzero and orthogonal
    to every such mode.
  - M-W: `ell_weight_zero` with w_sigma replaced by 1. The mutant fails exactly at "1 is a mode"
    (`B.modeC sigma ?k = 1`). See D7.
- Departures: D7 and D8 in `DEPARTURES.md`.
