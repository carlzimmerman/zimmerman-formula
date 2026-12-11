# SOB1 addendum A5: frozen criteria (S2b on all of R^3)

Carl's decision (2026-12-10). This file is committed alone, before any A5 Lean. Information only: it adopts nothing,
changes no gate word, and edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and L* stay FITTED.

Context. S2b (the action's 3-D field equation) is PROVED (PARTIAL) on boxes (SOB1 A1-A3). The remaining domain gap is
R^3 with a decay condition at infinity. The proposed route is exhaustion by boxes Q_n, with the steps:
- (1) a uniform-in-n energy bound;
- (2) local compactness and a diagonal subsequence;
- (3) the weak EL equation in the limit (Minty);
- (4) the deep-MOND decay |grad u| ~ sqrt(G M a0)/r.

## Status words

- **S2b PROVED ON R^3**: Lean proves existence of a weak solution on R^3 with the decay condition.
- **PROVED MODULO NAMED CLASSICAL THEOREM**: the same, with one named, published theorem as a Lean `Prop` (never an
  axiom).
- **NO-GO (PROVED)** for a route: Lean proves that a step of the route is false. This word applies to a route, not to
  S2b.
- **OPEN**: none of the above.

## A pre-registered expectation (stated before any Lean)

For a source of total mass M != 0, the deep-MOND tail |grad u| ~ k/r has F(|grad u|) ~ |grad u|^3, which integrates
like dr/r: its energy diverges logarithmically. Expected outcome:
- the variational exhaustion route fails at step (1), since the box minima tend to -inf;
- (1) and (4) are mutually exclusive;
- S2b on R^3 stays OPEN, with the renormalised route named.
The Lean targets test this expectation. If they fail, the expectation is reported as wrong.

## Targets (Lean module `SOB1/R3.lean`, namespace `SOB1.R3`, on E3 = EuclideanSpace R (Fin 3))

The energy density is SOB1's form B, P(w) = c fB(|w|/a0), with c > 0, a0 > 0 and
fB(t) = t^2 - 2t + 2 log(1 + t) (DRV1.fB).

- **T1 `fB_bounds`.** For t >= 0: fB is nondecreasing on [0, inf), fB(t) <= (2/3) t^3, and fB(t) >= t^3/3 for
  t in [0, 1].
- **T2 `tail_infinite_energy`.** Let u : E3 -> R satisfy |fderiv u x| >= k/|x| for all |x| >= R0, with k > 0. Then
  x |-> c fB(|fderiv u x|/a0) is NOT integrable on R^3: the deep-MOND tail has infinite energy.
- **T3 `unbounded_below`.** Let rho be integrable, supported in the closed ball of radius R0, with total mass M > 0.
  For every C there is a Lipschitz potential u of compact support with

      E(u) = int c fB(|fderiv u|/a0) + int rho u <= -C,

  and with the energy density integrable. The trial is u = -lambda psi_R(|x|), where psi_R = log(R/R0) on the ball,
  log(R/r) on the shell, and 0 outside. The bound is E <= log(R/R0) (2 c vol(B1) lambda^3/a0^3 - lambda M).
- **T4 (corollary, words).**
  - Every such u lies in H^1_0 of any box containing its support. So the box minima are <= E(u_R) and tend to -inf
    as the boxes grow: step (1) fails.
  - By T2, a field with step (4)'s tail has infinite energy, so it is not a finite-energy minimiser.
  - This corollary's embedding into SOB1's V is classical and is not formalised. It is disclosed in DEPARTURES.

## Words to report

- Exhaustion route (1)-(4) as stated: NO-GO (PROVED) if T2 and T3 compile.
- S2b on R^3: OPEN. The renormalised route is named in RESULT_A5:
  - subtract the spherical solution of the same mass (DRV1's monopole split);
  - solve for the zero-mass remainder in the homogeneous Orlicz-Sobolev space by Browder-Minty;
  - this is not formalised, because Mathlib has no Sobolev spaces on R^3.

## Hygiene and MUTATE

- Lean: zero sorry, standard axioms only (`sob1_a5_axioms.lean` / `.out`).
- Build: `LEAN_NUM_THREADS=2 lake build SOB1`, peak RSS <= 6 GB.
- The lakefile is not edited; the library root `SOB1.lean` gains the import.
- MUTATE twins (`sob1_a5_mutate.py`); every control exits 0 and every mutant exits != 0:
  - **M-fB**: `fB_bounds` with the upper bound (2/3) t^3 replaced by (1/3) t^3. False for small t.
  - **M-tail**: `tail_infinite_energy` with the lower bound k/|x| replaced by k/|x|^2 (a Newtonian tail). False for
    a field equal to k/|x|^2 outside R0.
  - **M-mass**: `unbounded_below` with M > 0 weakened to M >= 0. False for rho = 0, since then E >= 0.
- A DRV1 S2b / P2 patch is written in `SOB1_SPINE_PATCH.md` (section A5) and not applied.
