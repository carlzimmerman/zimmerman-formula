# ERGO1 — pre-registered falsifiers

These are consequences of the certified equations, not fitted claims. A failure kills the
named premise group; it does not get absorbed by adjusting a hidden parameter.

## F1 — Exact BTFR correction (form B versus the a0-line)

For a spherical ordinary source and a circular orbit,

```
form B:   v^4/(G M a0) = 1 + g/a0,
a0-line:  v^4/(G M a0) = 1 + g_N/a0 .
```

Set `y = g_N/a0`. On form B, `g/a0 = (y + sqrt(y^2+4y))/2`. The two predictions are distinct
for every `y > 0`:

| `y` | form B | a0-line |
|---:|---:|---:|
| 0.01 | 1.105124921972504 | 1.01 |
| 0.1  | 1.3701562118716424 | 1.10 |
| 1    | 2.618033988749895 | 2.00 |
| 10   | 11.916079783099616 | 11.00 |

These are two published interpolation functions (the "simple" function and Milgrom's
1999 `mu_hat`), so the novelty is the exact certified comparison, not the kernels. Wave 1
favours form B on the frozen SPARC pipeline; see `WAVE1_EMPIRICAL.md` for the large
absolute-chi-square caveat. F1 is the `eps=0`, `D0=0` truncation, not the full record
with `eps=0.003` and an active threshold. The physics red-team computes a `+0.706%`
shift in `v^4/(GMa0)` at `g_N=a0` for that `eps`. W2-A sharpens the boundary: the outer
law is exact only for `g_N >= 0.005690150124 a0`; below it the full relation is the linear
threshold branch, and the full relation has a floor instead of a deep-MOND limit. See
`WAVE2_THEORY.md`.

**Kill condition.** An exact, low-systematics BTFR measurement whose correction follows
`1+g_N/a0` rather than `1+g/a0`, or a positive-baryon solution satisfying both kernels,
falsifies the static chain. `formB_not_a0line` is the algebraic exclusion; the table is the
observational discriminator.

## F2 — Edge radius and shell mass

At threshold `D0`,

```
r_e = sqrt(G M_b/a0 * (1-D0)/D0^2),     M_shell/M_b = (1-D0)/D0 .
```

At `D0=0.0741`, `M_shell/M_b = 12.49527665317139`. With the constants listed in
`FIRST_PRINCIPLES.md`:

| `M_b` | canonical `r_e` | alt `r_e` |
|---|---:|---:|
| `1e10 M_sun` | 50.1107 kpc | 45.5833 kpc |
| `1e11 M_sun` | 158.4641 kpc | 144.1471 kpc |

For a thin shell, the projected profile is
`Sigma(R) = M_shell/(2 pi r_e sqrt(r_e^2-R^2))` for `0 <= R < r_e`, zero outside. The
enclosed projected mass is `M_shell * (1 - sqrt(r_e^2-R^2)/r_e)` and the mean surface
density inside `R` is that enclosed mass divided by `pi R^2` (a convergence only after
division by the critical surface density `Sigma_crit`); the edge is an integrable ring/break,
not a smooth continuation of the interior law. (The earlier draft omitted the factor `1/r_e`;
corrected in wave 1 before any empirical result was read.)

**Kill condition.** A deep, isolated-lens stack with no break at the predicted
`r_e ∝ sqrt(M_b)` scaling, or a shell mass inconsistent with (14), kills the threshold
reading. A neighbour-contaminated stack does not count as a clean test of this prediction.
The projection formula is standard shell geometry; the mass and radius follow only after
the explicit spherical mass bookkeeping is assumed. **The literal thin shell is an extra
model, not a consequence of P1–P4; earlier exact static work found no surface layer.**
Wave-1 local lensing products are `NOT TESTABLE` (see `WAVE1_EMPIRICAL.md`). Also, the sharp
ratio `12.4953` is below `14`, the lower end of the record's own required cold/ordinary ratio
`X`; it is not a lensing success.

## F3 — Vacuum-length/footing test

P4 gives `kappa = 1/2`, equivalently `a0 = c H/Z` under the flat Friedmann premise
with the **same density** in both equations. The canonical (`rho_Lambda`) and alternative
(`rho_crit`) footings are separate predictions: they use `H_Lambda = sqrt(Lambda/3)` and
`H0`, respectively, not a common `H`.

**Kill condition.** An independent determination of `a0`, `rho`, `c`, and `G` that excludes
`kappa = 1/2` on the chosen footing kills P4 for that footing. A mismatch on one footing is
not repaired by pooling it with the other. The SdS lapse theorem also forbids interpreting
`r_s` as an actual non-negative-mass Kottler horizon.

## F4 — No hidden rescue by a second kernel

The static certificate excludes the a0-line as a positive-baryon solution and proves that
`b != 1` members fail the one-scale ceiling.

**Kill condition.** A claimed rescue that changes `b`, changes the kernel, or adds a second
scale is a new theory and must be proved separately. It is not a parameter error bar on
this certificate.

## F5 — Non-vacuity controls

The static, vacuum, and edge premise groups have explicit witnesses, and 13 false Lean twin
statements must fail to compile.

**Kill condition.** If the master implications ever compile with a false twin, or if a
premise group is shown to be unsatisfiable, the certificate is invalid even if the final
formula still looks right.

Termination: ERGO1 falsifiers; wave-1 data results are reported separately in
`WAVE1_EMPIRICAL.md`; no gate word moves.
