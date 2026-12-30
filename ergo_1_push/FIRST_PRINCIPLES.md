# ERGO1 — the first-principles chain, its proofs, and its boundary

**Result.** A standalone Lean 4 development proves a conditional static algebraic chain. The
new mathematical content is the one-parameter family and the theorem that the stated ceiling
holds exactly at `b = 1`; the `b = 1` free energy, form-B law, BTFR, edge algebra, and
`kappa = 1/2` material already existed in this repository (see `PRIOR_ART.md`). The selection
is a normalization inside the chosen ansatz, not an empirical selection of nature's law.

**Scope.** This is a machine-checked implication from named physical premises, not an
unconditional theory of nature, a covariant field theory, or a derivation of the premises.
The certificate itself fits no data. Wave-1 empirical tests are separate and reported in
`WAVE1_EMPIRICAL.md`; no gate word moves and the canonical and alternative footings are never
pooled.

**Wave-2 correction.** P1/P2 are the `D0=0`, `eps=0`, spherical one-body truncation, not the
full record. The full relation has a threshold branch and an outer branch, and the pointwise
algebraic field is not the exact static disc equation. The precise branch conditions and the
scoped covariant obstruction are in `WAVE2_THEORY.md`; do not read the truncation below as
the full theory.

## 1. The four principles

Let `g_N` be the ordinary-matter pull, `g_c` the calm-sector pull, and `g = g_N + g_c`.

### P1 — Calm variational family (new law)

For `a0 > 0`, `b > 0`, `g_N >= 0`, and `x >= 0`, the static free energy is

```
F_b(x; g_N) = x^3/3 + b g_N x^2/2 - a0 g_N x .
```

The calm state is its non-negative global minimizer. Its Euler–Lagrange equation is

```
x^2 + b g_N x = a0 g_N .                                      (1)
```

This is the static-sector variational postulate. At leading order in the deep-MOND regime
(`x^2 ≈ a0 g_N`) it already contains the baryonic Tully–Fisher scaling for **every** `b`; what
it does not contain is the finite-acceleration interpolation. The family is kept general so
that the next principle selects a normalization rather than silently fixing `b = 1`.

### P2 — One-scale ceiling (new law)

The non-negative calm pull is strictly below `a0` for every finite `g_N`, and comes arbitrarily
close to `a0`. In symbols, with `g_c,b(g_N)` the non-negative root of (1),

```
g_c,b(g_N) < a0  for all g_N >= 0,
for every eps > 0 there is g_N >= 0 with a0 - eps < g_c,b(g_N).       (2)
```

No galaxy law, rotation curve, numerical value of `b`, or target value of `kappa` is
hard-coded in P2. However, P2 is formulated in terms of P1's root: `b` is an explicit
parameter, so P2 is not logically independent of P1.

### P3 — Total pull (reading)

```
g = g_N + g_c .                                                   (3)
```

### P4 — Vacuum-length reading (equivalent to `kappa = 1/2`; prior in the repo)

On a footing with `c, G, rho, r_s > 0`,

```
a0 = c^2/(2 r_s),       1/r_s^2 = G rho/c^2 .                     (4)
```

P4 is a law about a length, not a bound homogeneous in `kappa` and not a theorem of GR.
It is equivalent to `kappa = 1/2` for `a0 = kappa c sqrt(G rho)`; both directions are
proved. It is therefore not an independent numerical prediction, and the same length
principle already appears in `hy_41_flash_push/lean/FP1_Principles.lean`.

## 2. What is derived

### 2.1 The variational problem is well posed for every `b`

For any stationary `c`, Lean proves the exact gap identity

```
6 [F_b(x) - F_b(c)] = (x-c)^2 (2x + 4c + 3 b g_N).               (5)
```

The last factor is non-negative on `x,c,g_N >= 0`, so `c` is a global minimizer; the balance
equation excludes a second non-negative stationary point. Explicitly,

```
g_c,b(g_N) = (sqrt(b^2 g_N^2 + 4 a0 g_N) - b g_N)/2 .
```

`exists_unique_calm_minimizer` packages existence and stationary uniqueness for the whole
family. `exists_unique_global_minimizer` strengthens this: every non-negative global
minimizer is equal to the explicit calm root, not merely every stationary point.

### 2.2 The one-scale ceiling selects `b = 1`

For `g_N > 0`, two exact bounds are proved:

```
g_c,b < a0/b,                                                     (6)
a0 b g_N/(a0 + b^2 g_N) < g_c,b .                                 (7)
```

Now use P2:

* If `b > 1`, (6) keeps the pull below `a0/b < a0`, so it cannot approach `a0`.
* If `0 < b < 1`, choose `g_N = 2 a0/[b(1-b)]`. Then (7) gives `a0 < g_c,b`,
  contradicting the strict ceiling.
* If `b = 1`, (6) gives the ceiling and (7) gives the approach: for any `eps > 0`,
  `g_N = a0^2/eps` works.

Therefore

```
CalmCeiling a0 b  <->  b = 1 .                                    (8)
```

This is `ceiling_iff_b_eq_one`. `family_without_ceiling` proves the limited independence
statement that every `b > 0` has a non-negative stationary minimizer and every `b != 1` fails
the `a0`-ceiling. It does **not** prove mutual independence of P1–P4. Moreover,
`CeilingGeneral.lean` proves that every `b` has natural ceiling `a0/b`; thus P2 fixes the
ratio between the ceiling scale and P1's linear coefficient. It is a normalization of the
ansatz, not evidence that nature selected it.

### 2.3 The static law and its exact limits

At `b = 1`, (1) and (3) give

```
g_N = g^2/(a0+g),       g^2 = g_N(a0+g).                          (9)
```

This is `formB_of_balance`. The exact bounds include

```
g_c < a0,   g_c^2 < a0 g_N,   g_N <= g < g_N + a0       (g_N > 0). (10)
```

For a spherical Newtonian source `g_N = GM/r^2` and a circular orbit `v^2 = r g`,

```
v^4 = G M (a0+g) = G M a0 (1 + g/a0).                            (11)
```

There is no weak-field expansion in this theorem. The a0-line instead gives
`v^4 = GM a0(1+g_N/a0)`, and `formB_not_a0line` proves that no positive-baryon solution can
satisfy both kernels.

### 2.4 The free boundary and its conditional shell

At the threshold `g_c = D0 a0`, `0 < D0 < 1`, equation (1) yields

```
g_N,edge = a0 D0^2/(1-D0),    g_edge = a0 D0/(1-D0),             (12)
r_e^2 = G M_b/a0 * (1-D0)/D0^2,                                  (13)
M_shell/M_b = g_c/g_N = (1-D0)/D0 .                               (14)
```

Equation (13) is now Lean theorem `edge_radius_sq`, conditional on the explicit spherical
mass bookkeeping `M_b = r_e^2 g_N/G`. Equation (14) combines `edge_shell_ratio` with
`shell_baryon_ratio`, which additionally assumes `M_shell = r_e^2 g_c/G`. That bookkeeping
is a named reading, not a consequence of GR. The earlier `12.4878` value belongs to a
profile-dependent total-cold-mass calculation, not this sharp shell ratio.

**The thin shell is an extra model, not a derived consequence of P1–P4.** If it is assumed,
standard geometry gives the projected profile
`Sigma(R) = M_shell/(2 pi r_e sqrt(r_e^2-R^2))` for `0 <= R < r_e`, and zero outside; the
factor `1/r_e` is required by dimensions and total-mass normalization. `ShellLensing.lean`
proves the profile algebra, the exact enclosed projected mass
`M_shell(1-sqrt(r_e^2-R^2)/r_e)`, and the mean-surface-density formula
`M_shell(1-sqrt(r_e^2-R^2)/r_e)/(pi R^2)`. A lensing convergence additionally requires
division by `Sigma_crit`. But the repository's
`hy_41_flash_push/waves/w1_d03_d11/RESULT.md` found that the exact static solution has no
surface layer and that `12.4878` is a floor, not a shell. F2 must therefore be read as a
conditional thin-shell test, not an established prediction of the record's field theory. The
earlier draft's missing `1/r_e` was corrected before any empirical wave-1 result.

### 2.5 Vacuum length, `kappa`, and the de Sitter control

P4 implies

```
kappa = a0/(c sqrt(G rho)) = 1/2.                                 (15)
```

Conversely, `kappa = 1/2` reconstructs `r_s = c/sqrt(G rho)` and P4, so P4 is not an
extra independent number hidden beside `kappa`. With the flat Friedmann premise
`H^2 = 8 pi G rho/3` for the **same** density, (15) also gives

```
a0 = c H/Z,       Z = 2 sqrt(8 pi/3).                             (16)
```

The footing matters: `rho = rho_crit` gives `H = H0`; `rho = rho_Lambda` gives
`H = H_Lambda = sqrt(Lambda/3)`, not `H0`. Explicitly,
`a0_canonical = sqrt(Omega_Lambda) c H0/Z` while `a0_alternative = c H0/Z`; their ratio is
`sqrt(Omega_Lambda)`. The two predictions remain separate.

Finally, with `Lambda = 8 pi G rho/c^2`, the Kottler lapse at `r_s` is strictly
negative for every `M >= 0`: `r_s` is **not** an actual Schwarzschild–de Sitter horizon.
This negative control prevents the length law from being misread as a horizon theorem.

## 3. Non-vacuity

The premise groups are not empty:

* Static witness: `a0=2, b=1, g_N=g_c=G=M=r=1, v=sqrt(2), D0=1/2`.
* Vacuum witness: `c=G=rho=r_s=1, a0=1/2, H=sqrt(8 pi/3), Lambda=8 pi`.
* Edge/bookkeeping witness: `a0=2, G=M_b=M_shell=r_e=g_N=g_c=1, D0=1/2`.

All three witnesses and their master implications are Lean theorems.

## 4. What remains outside the certificate

1. **The physical truth and mutual independence of P1–P4.** Lean proves consequences only.
   No mutual-independence theorem exists; P2 is formulated on P1's root, P3 is a reading, and
   P4 is equivalent to the already-fitted `kappa = 1/2`.
2. **A covariant action and its field equations.** The present variational principle is a
   static, threshold-less, `eps = 0`, spherical one-body truncation. It is not the full static
   sector of the record's action at `D0 = 0.0741`, `eps = 0.003`, or a general non-spherical
   AQUAL PDE. No claim is made about gravitational waves, post-Newtonian coefficients, global
   existence, cosmological perturbations, or nonlinear stability. The recorded HFA1/D04 no-gos
   constrain any covariant completion.
3. **A derivation of `D0`, `eps`, the cold share `5.41`, or any footing.** They remain inputs.
   `5.41` is not used in any theorem here. The vacuum result is conditional on which density
   is inserted.
4. **Lensing without a reading.** Spherical mass bookkeeping is explicit. A literal thin shell
   is an additional model, and no-slip/relativistic lensing is not derived. Earlier exact static
   work found no surface layer.
5. **Empirical adequacy.** Wave 1 is reported in `WAVE1_EMPIRICAL.md`. The exact-BTFR
   comparison favours form B over the a0-line on the frozen SPARC sample and robustness rows,
   but the absolute chi-square is poor and this is not a full-theory test. The edge/shell
   prediction is `NOT TESTABLE` with the local lensing products.
6. **Independent review.** Three red-team lanes and a separate reproduction have now run.
   Their findings are preserved in `redteam_*/`; this file incorporates the substantive
   corrections. That is review of this package, not independent observational confirmation.

## 5. Reproduction

From the repository root:

```
python3 -B ergo_1_push/run_all.py
```

This runs the 16 independent symbolic/numeric checks, requires the `b=1.2` mutation to fail
15/16, compiles all Lean modules from source into a fresh temporary directory, checks all 47
captured axiom lists, requires at least one error inside each false twin's own source block,
and audits the 30-node premise DAG. Results are in `ergo_1_push/run/`. The separate
`python3 -B ergo_1_push/run_empirical.py` reproduces the SPARC comparison, the independent
optimizer check, and the edge-admissibility analysis.

## 6. Arithmetic note for the record

At the record's `D0 = 0.0741`, equation (14) gives

```
M_shell/M_b = 1/0.0741 - 1 = 12.49527665317139.
```

The value `12.4878` in the earlier smoke/D11 work is not the exact ratio for that `D0`;
it is a profile-dependent total-cold-mass floor, not a sharp shell ratio, and is not used here.
With `G=6.67430e-11`, `M_sun=1.98847e30 kg`, `kpc=3.0856775814913673e19 m`,
canonical `a0=9.3603e-11`, and alternative `a0=1.1312e-10`, equation (13) gives

| `M_b` | canonical | alt |
|---|---:|---:|
| `1e10 M_sun` | 50.1107 kpc | 45.5833 kpc |
| `1e11 M_sun` | 158.4641 kpc | 144.1471 kpc |

Against the GRH3B **outer-grid radii at its reported worst miss**, `48/44` and
`155/141 kpc` (`closure_2026_12_26/GRH3B_blind_second_program/grh3b_grade.out`), the
fractional differences are `+4.40%/+3.60%` and `+2.23%/+2.23%` (canonical/alt). These are
regression comparisons, not fits and not observational edge detections; the `2–3%` blanket
description in the smoke note is not accurate for the `1e10` entries.

Termination: ERGO1; conditional certificate only; no adoption and no gate movement.
