# BHS1 addendum A10 — the bifurcation sphere and the glued extension (frozen criteria)

This file is committed ALONE, before any A10 Lean file, script, build or number.

- **Decision.** Carl's decision (2026-12-11): keep pushing; Lean certifies.
- **Gap.** DRV1 A20 left S18-chart without coverage of r = 0, the axis, the bifurcation sphere, the second exterior,
  and a single statement over the glued maximal extension. A10 attacks the bifurcation sphere and the gluing.
- **Scope.** Information only: adopts nothing, changes no gate word, edits no DRV1 file (a patch is written
  instead), does not touch BHN1 or the A5-A9 Lean files. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
- **Case.** Lambda = 0, M > 0 (Schwarzschild; Kruskal coordinates are explicit from (t, r) in region I). SdS is
  named as not attempted unless reached.

## 1. The decisive question first

Does the stealth configuration (metric, clock T with Q = 1, free fall, P = 0) extend smoothly to the bifurcation
sphere? Two separate questions, never merged:

- **Q-PG.** Does the A5/A9 clock itself extend? On region I, T_PG = t + g(r) with g' = v/f, v = s sqrt(2M/r).
  Task: express T_PG through the Kruskal coordinates U = -sqrt(r/2M - 1) e^{(r-t)/4M} and
  V = sqrt(r/2M - 1) e^{(r+t)/4M}. Prove in Lean whether T_PG has a finite limit at the bifurcation sphere
  (U = V = 0) and at the past horizon (V = 0) for s = +1, and at the future horizon (U = 0) for s = -1.
  Also prove that the s = +1 and s = -1 clocks are different configurations on region I (not a constant shift),
  so they cannot be glued into one PG configuration.
- **Q-ANY.** Does some free-fall unit timelike clock (g^ab T_a T_b = -1) exist through the bifurcation sphere at
  all? A candidate is the Gaussian-normal (Novikov) time from the time-symmetric slice U + V = 0. Checked by K0
  (sympy and numerics, labelled), and by Lean only if reached.
- **Link to A5.** Lean proves that T = t + g(r) with g' = v/f turns Schwarzschild's -f dt^2 + dr^2/f into A5's PG
  form -(1 - v^2) dT^2 + 2 v dT dr + dr^2. This makes T_PG exactly the clock A5-A9 certify.

## 2. The axis and r = 0

Both are stated in words as EXCLUDED, NOT PROVED:
- **The axis** is a coordinate boundary of (theta, phi). A second angular chart would cover it; not formalised.
- **r = 0** is the curvature singularity: no chart, no field equations.

## 3. Controls

- **K0 (sympy).**
  - g' = v/f symbolically.
  - The Kruskal identity for T_PG, at random points.
  - The Kruskal metric -(32M^3/r) e^{-r/2M} dU dV + r^2 dOmega^2, with r(UV) implicit, has G_ab = 0 symbolically,
    including at U = V = 0.
  - Numerics: the Gaussian-normal clock from U + V = 0 near the bifurcation sphere, i.e. a nonzero Jacobian of
    (X, tau) -> (U, V) at (0, 0) and g^ab tau_a tau_b = -1 at grid points in all four quadrants.
  - A K0 `--mutate` run plants a false expectation and must exit 1.
- **MUTATE twin (Lean).** Planted false statements (for example: T_PG has a finite limit at the bifurcation
  sphere) must fail, exit 1.
- **Axioms.** Every new main theorem is on [propext, Classical.choice, Quot.sound]. 0 sorryAx; no sorry, axiom or
  native_decide.
- **Build.** lakefile.toml is re-read before any edit. An edit is expected to be unnecessary: the module sits
  under `BHS1.H`.

## 4. Words

The peer's three words, scoped so that the PG clock and "any clock" are never confused:

- **S18 ON THE MAXIMAL EXTENSION (modulo Carroll 4.66)**: Lean proves (A)'s P = 0 equations on a chart covering
  the bifurcation sphere, with a clock that is regular there, and the gluing to the PG charts on overlaps.
- **BLACK-HOLE BRANCH ONLY (no-go at the bifurcation sphere, proved)**: only if Lean proves that NO free-fall unit
  clock extends to the bifurcation sphere.
- **PG CLOCK: BLACK-HOLE BRANCH ONLY (no-go proved); EXTENSION WITH ANOTHER CLOCK: NOT DONE IN LEAN (exists by
  K0 / textbook)**: Lean proves the PG clock diverges at the past horizon and the bifurcation sphere, but the
  existence of another clock is only checked by K0 or cited.
- **NOT DONE (which step)**.

**Guess (before any work):** the third word. My expectation, to be checked, not assumed:
- T_PG = 4M ln V + h(r) with h finite at r = 2M, so T_PG -> -infinity exactly on V = 0, including the bifurcation
  sphere, and stays finite across U = 0.
- A Novikov-type clock exists (Gaussian normal coordinates).
- Kruskal curvature in Lean is a new engine, not attempted in this push.
