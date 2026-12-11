# BHS1 addendum A6 — RESULT: the matter variations of (A) in Lean; CovariantELForm reduced to Hilbert

Criteria: `FROZEN_CRITERIA_A6.md` (committed alone first, a8a2100725). Carl's decision (2026-12-10). Information only:
adopts nothing, changes no gate word, edits no DRV1 file. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED.

## Verdict

**S18: PROVED MODULO HILBERT (literature).**

- The matter part of action (A) is written in Lean as one explicit real function `Ldens` of the jet. The jet is
  (G^ab, d_c G^ab, d_aT, d_a d_bT, P_a, d_b P_a, lambda):

      L_m = sqrt(-g) [ mu^2 (Q-1)^2/(2K) + P.A - W(K|P|) - gam F(Pi) + lambda n.P ]

  - sqrt(-g) = 1/sqrt(-det G). det is the written 24-term Leibniz sum `det4`.
  - g_ab = cof(G)_ba/det G, with `cof` written out and proved to be the inverse (`laplace`, `gl_inverse`).
  - d_c g_ab = -g_ad d_cG^de g_eb; Gamma comes from g and dg.
  - Q = sqrt(-G^ab T_a T_b), n_a = -T_a/Q; d_aQ and d_a n_b come from the jets.
  - A_m = n^a (d_a n_m - Gamma^c_am n_c).
  - Pi = G^bc (d_bP_c - Gamma^d_bc P_d) - G^bc P_b A_c, and |P| = sqrt(G^ab P_a P_b).
- Every variation is a Mathlib `HasDerivAt` along a slot line of `Ldens`. No variational calculus is assumed.
  Module: `fable_independent_2026/lean_2026/BHS1/Variations.lean`, namespace `BHS1.A6`, 654 lines, 56
  theorems/lemmas. Standard axioms only, zero sorry.
- **Only premise left: `HilbertVariation`.** It states that the metric EL of sqrt(-g)(R - 2 Lam)/(4K) with respect to
  G^mn is sqrt(-g)(G_mn + Lam g_mn)/(4K). This is Hilbert's theorem (literature). `CovariantELForm` (A5) is now
  exactly this statement plus nothing.

## What Lean proves

**mu_K sector, at ANY jet** (det G < 0, Q > 0; symmetry of G is not assumed):
- `det_line` is Jacobi's formula from the written determinant: d det(G + eps E)/d eps = sum cof_ab E_ab.
- `Sg_line`: d sqrt(-g) = -(1/2) sqrt(-g) g_nm dG^mn.
- `mu_metric_var`: d/dG^mn of sqrt(-g) mu^2 (Q-1)^2/(2K) is
  sqrt(-g) [-mu^2 (Q-1) T_m T_n/(2KQ) - (1/2) g_nm mu^2 (Q-1)^2/(2K)].
- `mu_clock_var`: d/d(d_mT) is -sqrt(-g) (mu^2/K) ((Q-1)/Q) (G_mn + G_nm)/2 T_n. That equals the frozen
  -sqrt(-g)(mu^2/K)(Q-1)/Q G^mn T_n for symmetric G.

**P sector, at any jet with P = 0, dP = 0** (W'(0) = 0, F differentiable at 0, F'(0) = dF0 arbitrary):

| slot | theorem | derivative |
|---|---|---|
| G^mn | `var_G` | sqrt(-g) E_mn [mu_K part] - (1/2) sqrt(-g) g_nm E_mn (-W(0) - gam F(0)) |
| d_c G^ab | `var_dG` | 0 |
| d_mT | `var_T1` | the mu_K clock variation (the P terms add 0) |
| d_a d_bT | `var_T2` | 0 |
| P_c | `var_P` | sqrt(-g) [G^cb A_b + lambda n^c + gam F'(0) (G^ab Gamma^c_ab + G^cb A_b)] |
| d_bP_c | `var_dP` | -gam sqrt(-g) F'(0) G^bc |
| lambda | `var_lam` | 0 (= sqrt(-g) n.P) |

- W(K|P|) has a kink at P = 0. `W_abs` / `W_sqrt` prove that eps -> W(k |eps|) has derivative 0 at 0 when W'(0) = 0
  (little-o argument). The A5 device of a direction field e (D39) is therefore no longer needed.

**Euler-Lagrange operators** (`ELg`, `ELT`, `ELP`, `ELlam`) are built from those `deriv`s and A5's chart partials `pd`:

    E_slot - d_c (dL/d(d_c slot)) + d_a d_b (dL/d(d_a d_b slot))

The total derivatives dropped by the integration by parts are written in the module header:
- d_c(dL/d(d_c phi) delta-phi), for the first-derivative slots;
- d_a(dL/d(d_a d_bT) d_b delta-T - d_b(dL/d(d_a d_bT)) delta-T), for the clock's second-derivative slot.

**On the Painleve-Gullstrand SdS chart** (r in US: r > 0, 0 < f < 1; sin theta > 0):
- The background jet `j0` is A5's inverse metric with its chart derivatives, clock T = x0, and P = dP = lambda = 0.
- `Q_j0`: Q = 1.
- `Sg_j0`: sqrt(-g) = r^2 sin theta.
- `gl_j0`: g = A5's metric.
- `dgl_j0`, `Gm_j0`: the jet Gamma equals A5's chart Christoffel symbols `Gam`.
- `A_j0`: A = 0, free fall, for a general C^1 v.
- `div_identity`: d_b(sqrt(-g) G^bc) + sqrt(-g) G^ab Gamma^c_ab = 0, from sympy tables (r^2 sin theta G^bc and its r,
  theta derivatives), each proved in Lean.
- `ELg_value`: the metric matter EL is (1/2) sqrt(-g) g_nm (W(0) + gam F(0)). It is 0 for W(0) = F(0) = 0; the mu_K
  part vanishes because Q = 1.
- `ELT_zero`, `ELlam_zero`.
- `ELP_zero`: the P EL is 0 for every F'(0). It combines var_P, var_dP, A = 0 and the divergence identity.
- **`stealth_solves_A_hilbert`:** for every s = +-1, M, Lam, mu, gam (every L*), K, and every W, F with
  W(0) = W'(0) = 0 and F(0) = 0, and any ELgrav satisfying `HilbertVariation`, the full system holds: ELgrav + ELg = 0
  in all 16 components (through A5's `sds_einstein`), with clock, P and lambda EL = 0.

## Checks

- **Build:** `lake build BHS1` exit 0 (`bhs1_a6_build.out`). `BHS1.Variations` compiles in about 11-19 s.
  - Memory (D37 convention): peak memory footprint **326 MB**, the actual memory. Maximum RSS 6.51 GB, dominated by
    memory-mapped read-only Mathlib .olean pages (a one-line Mathlib file reads 5.73 GB, D37).
- **Axioms:** `bhs1_axioms.out` has 112 lines, all `[propext, Classical.choice, Quot.sound]`. That includes 24 new
  `BHS1.A6.*` lines. Zero sorry.
- **K0** (`bhs1_a6_k0.py` / `.out` / `.json`): sympy builds the same jet density independently (determinant by
  Berkowitz, inverse by adjugate) and differentiates along each slot line.
  - Two seeded random-rational jets per sector; 61 slot comparisons: mu metric, Jacobi, mu clock (4), var_G,
    var_dG (4), var_T1 (4), var_T2 (4), var_P (4), var_dP (6), var_lam.
  - Lean formula beside sympy's, difference to 60 digits: worst |diff| 7.0e-192 (zero within working precision).
  - Background, symbolic in r, theta, M, Lam for s = +1 and -1: Q = 1, sqrt(-g) = r^2 sin theta, A = 0, divergence
    identity 0 (c = 0 after sqrt((Lam r^3 + 6M)^2) = Lam r^3 + 6M), P EL 0.
  - **K0 PASS.**
- **MUTATE:**
  - `BHS1_A6_MUTATE.lean` restates (M-a) Jacobi with +(1/2) and (M-b) the gamma_L term of var_P with -, using A6's own
    proofs verbatim. Both fail at their final algebra step; exit 1 (`bhs1_a6_mutate_lean.out`).
  - The sympy twin (`--mutate`) also fails: worst |diff| 2.35, K0 FAIL (`bhs1_a6_k0_MUTATE.*`).
- `lakefile.toml` was re-read; it was not edited (the `BHS1` lean_lib already exists). `BHS1.lean` gains
  `import BHS1.Variations`; `BHS1_Axioms.lean` gains 24 lines.

## What the premise still contains, and what it does not

- Still contains (literature): Hilbert's variation of sqrt(-g)(R - 2 Lam). Mathlib has no curvature variational
  calculus. The premise is stated as a property of an abstract `ELgrav` on the chart.
- No longer contains: the mu_K variations, the P-sector variations, the Jacobi formula, the W kink, the divergence
  identity, free fall. All of these are Lean theorems now.
- Outside Lean (D41): the integration-by-parts identity itself, i.e. that these EL operators are what the variation of
  the integral gives once the written total derivatives are dropped. That identity is the definition of an EL operator
  for a first/second-order density; it is stated, not proved.

## Words

- **S18: PROVED MODULO HILBERT (literature).** By-hand guess (frozen): PROVED MODULO HILBERT. Agrees.
- The cost was as guessed: the written determinant, and the Gamma-from-jets bookkeeping (`dgl_j0`, `Gm_j0`).
- Patch for DRV1: `BHS1_A6_S18_PATCH.md` (not applied). Departures D41-D44 in `DEPARTURES.md`.
