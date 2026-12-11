# BHS1 addendum A10 — the bifurcation sphere and the glued extension: RESULT

Criteria: `FROZEN_CRITERIA_A10.md` (committed alone, 426bc1a8f8). Carl's decision (2026-12-11). Information only:
adopts nothing, changes no gate word, edits no DRV1 file (patch: `BHS1_A10_S18_PATCH.md`, not applied), does not touch
BHN1 or the A5-A9 Lean files. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Case: Lambda = 0, M > 0.

## Word: **PG CLOCK: BLACK-HOLE BRANCH ONLY (no-go proved); EXTENSION WITH ANOTHER CLOCK: NOT DONE IN LEAN (exists by K0 / textbook)**

The stealth configuration that S18 certifies, with the PG clock, cannot be extended to the bifurcation sphere. The
s = +1 clock diverges to -infinity on the whole past horizon; the s = -1 clock diverges to +infinity on the whole
future horizon. Both diverge at the bifurcation sphere. Lean proves this.

This is NOT a no-go for the stealth hole as such. A different free-fall unit clock, the Gaussian-normal (Novikov)
time from the time-symmetric slice, passes smoothly through the bifurcation sphere. The Kruskal metric is vacuum
there. K0 checks both, and both are textbook GR, but neither is in Lean. So the peer's word
"BLACK-HOLE BRANCH ONLY (no-go at the bifurcation sphere, proved)" does NOT apply: it would require that no clock at
all extends, and that is false.

## 1. The decisive question

**Q-PG (Lean, `BHS1/H/Bifurcation.lean`).**

| statement | Lean |
|---|---|
| T = t + g(r), g' = v/f, maps -f dt^2 + dr^2/f to A5's -(1-v^2) dT^2 + 2v dT dr + dr^2 | `pg_metric`, `gPG_hasDeriv` |
| Kruskal: UV = -(r/2M - 1) e^{r/2M} | `kruskal_UV` |
| **T_+ = 4M log V + h(r)**, h(r) = 2 sqrt(2Mr) - r + 2M log(2M/(sqrt r + sqrt 2M)^2), h continuous at 2M | `Tp_kruskal`, `hPG_cont` |
| **T_- = -(4M log(-U) + h(r))** | `Tm_kruskal` |
| any approach with V -> 0+, r -> rho > 0: T_+ -> -infinity | `Tp_atBot` |
| any approach with -U -> 0+, r -> rho > 0: T_- -> +infinity | `Tm_atTop` |
| t = 0, r -> 2M+: (U, V) -> (0, 0), T_+ -> -infinity, T_- -> +infinity | `bifurcation_path` |
| neither PG clock has a finite limit at the bifurcation sphere | `no_limit_Tp`, `no_limit_Tm` |
| T_+ - T_- = 2 g(r), not constant on region I | `branches_differ` |

**Readings.**
- T_+ is finite across the future horizon U = 0, where V > 0, and diverges exactly on V = 0.
- The action depends on T only through dT, so a constant shift is no change. `branches_differ` shows that the two
  PG configurations are genuinely different fields on region I, so they cannot be glued into one PG
  configuration.
- Taken together, the PG-clocked stealth hole lives on regions I ∪ II for s = +1, which is the black-hole branch
  of A9, and on I ∪ IV for s = -1.

**Q-ANY (K0, not Lean).**
- **Kruskal vacuum (sympy):** the Kruskal metric -(32M^3/r) e^{-r/2M} dU dV + r^2 dOmega^2, with r(UV) implicit,
  has G_ab = 0. This is checked symbolically with U V eliminated, valid off U = 0, and separately at U = V = 0
  (r = 2M).
- **Gaussian-normal clock (numerics, M = 1):** radial geodesics leave the slice U + V = 0 orthogonally. The map
  (X, tau) -> (U, V) has |det J| >= 0.82 on the grid X, tau in [-0.4, 0.4], and g^ab tau_a tau_b = -1 to 7.5e-12
  at 25 grid points in all four quadrants and at U = V = 0.
- **Consequence:** tau is a smooth free-fall unit clock through the bifurcation sphere (free fall by
  construction).
- **Why P = 0 then works:** at P = 0 and lambda = 0, A5 shows that (A)'s equations reduce to Einstein + Lam g = 0,
  Q = 1 and A = 0. Here these are Kruskal vacuum, the eikonal and geodesic flow. So (Kruskal metric, tau, P = 0)
  is a stealth configuration through the bifurcation sphere at the K0 / textbook level (Gaussian normal
  coordinates: Wald §3.3; Novikov coordinates cover the whole Kruskal manifold: MTW §31.4).
- **What Lean lacks:** this reduction is proved in Lean only for A5's PG metric family, not for a general chart.

## 2. What is missing for S18 ON THE MAXIMAL EXTENSION (named, not attempted)

1. A Lean curvature engine for metrics depending on (U, V) through r(UV). r is defined by the inverse of
   (r/2M - 1) e^{r/2M}, with the implicit-function derivative. Then Kruskal vacuum in Lean.
2. A Lean statement of A5's reduction for a general chart: Q = 1 forces A = 0 (a hypersurface-orthogonal unit
   geodesic congruence), and at P = 0 the remaining equations are Einstein's.
3. The Gaussian-normal clock in Lean: local existence near the slice, the exponential-map / ODE route.
4. Gluing: on region I ∪ II this clock differs from T_PG, so the glued object is (Kruskal metric, Novikov clock),
   not the PG configuration. Overlap statements compare metrics (a diffeomorphism), not clocks.
5. SdS (Lambda > 0): not attempted.

## 3. The axis and r = 0 (excluded, not proved)

- **The axis** (sin theta = 0) is a coordinate boundary of (theta, phi). A second angular chart covers it; the
  configuration is spherically symmetric. Not formalised.
- **r = 0** is the curvature singularity: no chart, no field equations.

## 4. Controls

- **K0** — `bhs1_a10_k0.py` → `.out`, `.json`: ALL OK, exit 0.
  - (a) g' - v/f = 0 (sympy).
  - (b) Both Kruskal identities hold at 200 random points to 1.5e-42 (mpmath, 50 digits). On t = 0, M = 1, as
    r - 2M goes 0.2 -> 2e-12: U, V -> 0 and T_+ goes -3.3 -> -54.0, about 2M log(r - 2M).
  - (c) Kruskal G_ab = 0.
  - (d) As above.
- **K0 MUTATE** — `bhs1_a10_k0_MUTATE.out`: the planted expectation "T_+ > -10 at r = 2M(1 + 1e-12)" fails
  (T_+ = -54.03), exit 1, with its own JSON.
- **Lean MUTATE twin** — `BHS1_A10_MUTATE.lean` → `bhs1_a10_mutate_lean.out`: planted "T_+ -> 0 at the bifurcation
  sphere" and "T_+ - T_- constant". 2 errors, exit 1.
- **Axioms** — `BHS1_A10_Axioms.lean` → `bhs1_a10_axioms.out`: 13/13 main theorems on [propext,
  Classical.choice, Quot.sound]. 0 sorryAx; no sorry, axiom or native_decide.
- **Build** — `bhs1_a10_build.out`: `lake build BHS1.H.Bifurcation` from scratch (its olean deleted), exit 0,
  23.8 s, peak RSS 0.33 GB. No lakefile edit: the module sits under the `BHS1` root.
