# ERGO1 prior-art and novelty ledger

This ledger was written after the independent red-team review. It replaces any broader novelty
impression given by the first commit. "Prior" means prior in this repository unless an external
reference is named. No external-priority claim is made.

## What was already in the repository

| ingredient | exact prior evidence |
|---|---|
| cubic `b=1` calm free energy, unique stationary minimizer | `hy_41_flash_push/lean/FP1_Principles.lean:16-17`, `FP2_StaticLaw.lean:10-16` |
| form-B law, closed-form calm root, exact BTFR and `1+g/a0` correction | `hy_41_flash_push/lean/FP2_StaticLaw.lean:45-104` |
| edge pulls, shell-mass ratio, `r_e ∝ sqrt(M_b)` | `hy_41_flash_push/lean/FP3_ObstacleEdge.lean:13-75` |
| vacuum-length principle and `kappa=1/2` | `hy_41_flash_push/lean/FP1_Principles.lean:35-37`, `FP4_KappaNoGo.lean:13-39` |
| integrated master chain | `hy_41_flash_push/lean/FP6_Master.lean:26-47` |
| `a0=cH/Z`, `Z=2 sqrt(8 pi/3)` | `a0kit/a0kit.py:39-52`; `fable_independent_2026/L230_one_number.py:89-93` |
| a0-line and its status as a published interpolation | `a0kit/a0kit.py`; `prep_2026/equation_book/VERIFY.md:36-45` |
| profile-dependent meaning of `12.4878` and the no-surface-layer result | `hy_41_flash_push/waves/w1_d03_d11/RESULT.md:29-42,145-158` |

External context identified in the physics red-team: the `b=1` law is the standard "simple"
MOND interpolation in the family discussed by Famaey & Binney and Zhao & Famaey; the a0-line
is Milgrom's 1999 interpolation; the cubic term is the non-analytic `|field|^3` structure
known from Blanchet & Le Tiec (2008, 2009). These references were not independently
re-reviewed here, so they are context, not a systematic literature-priority search.

## What is new in ERGO1

The following are new to the ERGO1 package. They are not necessarily new to the repository
or to the external literature.

* the general-`b` free-energy family `x^3/3 + b g_N x^2/2 - a0 g_N x`;
* the explicit ceiling selection theorem `CalmCeiling a0 b <-> b=1`;
* the two-sided general-`b` bounds and the general natural-ceiling theorem
  `CeilingValue (a0/b) a0 b`;
* full non-negative **global** minimizer uniqueness, not only stationary uniqueness;
* the exact a0-line BTFR correction in Lean and the no-common-positive-solution theorem;
* the free-boundary radius theorem `edge_radius_sq` in this package, conditional on
  explicit spherical bookkeeping (the formula itself is prior in `FP3_ObstacleEdge.lean`);
* the exact thin-shell projection/enclosed-mass/mean-convergence identities (with the
  normalization correction recorded in `ERRATA.md`);
* non-vacuity witnesses for the static, vacuum, and edge premise groups, the false-twin
  build, the premise DAG,
  and the integrated reproducible package;
* the wave-1 empirical comparison and its independent optimizer reproduction.

## What the selection theorem does and does not mean

For every `b > 0`, the calm root has natural ceiling `a0/b`. Relabeling `a0' = a0/b`
makes the ceiling property automatic. Thus `b=1` is not an independent physical member
selected from a family that already had one scale; it is the condition that the ceiling scale
coincides with the coefficient of P1's linear term. The theorem is exact and useful as a
normalization, but it is not evidence for P1 or P2.

The deep-MOND limit `g_c^2 ~ a0 g_N` is also common to every `b`. The ceiling selects only
the finite-acceleration interpolation. The certificate therefore does not derive the
existence of MOND phenomenology from nothing.

## Bottom line

The new work is a **carefully audited extension and correction of existing static algebra**,
plus a genuinely useful empirical kernel comparison. It is not a new covariant theory, and
the `b=1` chain must not be presented as originating in ERGO1.

Termination: prior-art ledger; no external adoption; no gate movement.
