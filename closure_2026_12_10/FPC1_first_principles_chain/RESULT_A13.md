# FPC1 addendum A13 (INT) — RESULT: BACKGROUND ON AN INTERVAL PROVED (with a matter witness); I1 PROVED

Lane FPC1, addendum A13, 2026-12-10, criteria `FROZEN_CRITERIA_A13.md` (committed alone first). Carl's decision
(2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. The cold
component is cold dark energy.

## The word

**BACKGROUND ON AN INTERVAL PROVED (with a matter witness).** I2, I3, I4 (dust + Lambda, not the fallback) and I5
hold; 70 declarations, every one on propext / Classical.choice / Quot.sound only, 0 sorryAx, no sorry / axiom /
native_decide in the source, 0 errors or warnings in the build log; all three twins fail on their planted claims.
**I1: PROVED** (both signs of rho_L).

## What this means

The earlier master theorem's background premise (`FPC1.EinsteinFRW`: a > 0 and Einstein's equation at every real
time) is met only by a universe with no positive matter density. Nothing it proved is false, but for a universe with
matter it was empty. The interval form `EinsteinFRWOn` replaces it: same fields, every time restricted to an open,
preconnected set I containing 0, and it has a solution with matter.

## Theorems (`FPC1_A13.lean`, namespace FPC1A13; imports FPC1_A1 and named Mathlib modules)

- Localisation. `pd_congr` (I open, f = g on the slab {y | y 0 ∈ I}, x 0 ∈ I => pd σ f x = pd σ g x);
  `christoffel_at` (pointwise: a(x0) > 0, HasDerivAt a A' x0); `pd_Chr_on`, `ricci_on`, `einstein_on`, `pd_Gup_on`,
  `bianchi_on`, `conservation_of_einstein_on`, `conservation_on`: ELV1's computations with hypotheses
  `IsOpen I`, `∀ t ∈ I, 0 < a t`, `∀ t ∈ I, HasDerivAt a (a' t) t`, `∀ t ∈ I, HasDerivAt a' (a'' t) t`,
  conclusions at every x with x 0 ∈ I. `const_on`: zero derivative on an open preconnected set => constant there.
- I2 `structure EinsteinFRWOn (I) (G H0 X)`: A1's fields with `∀ t ∈ I`; `efe : ∀ y, y 0 ∈ I → ∀ μ ν, Gup a y μ ν =
  (8πG) TT a (ρL + (n + X n)) (-ρL + 0) (y 0) μ ν`; `matter_conserved` on the slab; `I_open : IsOpen I`,
  `I_conn : IsPreconnected I`, `zero_mem : 0 ∈ I`; `a_zero`. `Set.Ioi tb` instantiates it (I4).
- I3 (each for `E : EinsteinFRWOn I G H0 X`, t ∈ I): `dm`, `rhoL_deriv_zero`, `rhoL_const` (ρL t = ρL 0),
  `conserved` (n' = -3(a'/a) n), `friedmann` ((a'/a)^2 = 8πG/3 (n + X n + ρL t)), `dust` (n t = n 0 / a t^3),
  `expansion` (needs 0 < H0), `a0_const`, `rhoCrit_total`. `T8BackgroundOn FP E` holds the seven background conjuncts
  of `T8Holds` / `T6Holds` with `∀ t ∈ I` (dust, expansion, Friedmann, ρL' = 0 ∧ ρL const, a0tie const, the canonical
  a0 identification, rhoCrit total); `T8_background_on FP E` proves it from `EinsteinFRWOn` alone.
- I4 `consistentOn_matter` (0 < G, 0 ≤ X, 0 < ρ, 0 < m): ∃ tb < 0, ∃ E : EinsteinFRWOn (Ioi tb) G H0 X with
  E.n 0 = m, E.ρL 0 = ρ, E.n t > 0 for t > tb, and E.a t^3 = (1+X) m/ρ · sinh^2(sqrt(6πGρ)(t - tb)). Einstein's
  equation verified in ELV1's form, all sixteen components (`witness`, through `friedmann_w`, `accel_w`).
  Named closed form (for a clock on it): `Mw`, `βw`, `tbw` (= -arsinh(sqrt(ρ/M))/β), `Sw`, `Kw`, `aw`
  (= ((M/ρ) Sw^2)^(1/3)), `aw'`, `aw''`, `nw`, `nw'`, `witness hG hX hρ hm H0 : EinsteinFRWOn (Ioi (tbw G X ρ m))`;
  `witness_a_cube` (t > tb: a t^3 = Mw/ρ · sinh(βw (t - tbw))^2), `witness_sinh_pos` (t > tb: 0 < sinh(βw (t - tbw))),
  `witness_fields` (a = aw, n = nw, ρL = ρ, a 0 = 1, n 0 = m), `aw_zero`, `tbw_neg`.
  `T8_background_matter FP (0 < ρ) (0 < m)`: an interval background with matter on which `T8BackgroundOn` holds.
- I5 `ofGlobal E : EinsteinFRWOn univ G H0 X` for every `E : FPC1.EinsteinFRW G H0 X` (same functions);
  `T8_background_ofGlobal`: the interval block holds for it, so nothing proved before is lost.
- I1 `no_global_matter (E : FPC1.EinsteinFRW G H0 X) : ¬ (0 < E.n 0)`; `global_n_nonpos : E.n 0 ≤ 0`. Cases:
  `no_global_negLambda` (E.ρL 0 < 0 => False, no matter hypothesis: the ii component `accel_global` gives
  2a''/a = 8πG ρL - (a'/a)^2 < 0, a' strictly decreasing, a reaches 0 on one side); `no_global_matter_nonnegLambda`
  (0 ≤ E.ρL 0, 0 < E.n 0 => False: a'^2 a = (8πG/3)((1+X) n0 + ρL a^3) ≥ d > 0, a' never 0 and keeps one sign by the
  intermediate value theorem, |a'| ≥ min(1, d) where a ≤ 1, then `no_pos_left` / `no_neg_right` by the mean value
  theorem).

## Twins (`mutate/`, output `fpc1_a13_mutate.out`; each imports the built main olean, exit 1)

- I-M1: a global `FPC1.EinsteinFRW 1 1 0` with n 0 = 1 built from the witness by claiming every real t lies after tb:
  fails at that claim (linarith). - I-M2: constancy on (-3, -2) ∪ (-1, 1) without a connectedness field (false:
  f = 1 on the left piece, 0 on the right); the planted preconnectedness proof fails (linarith). - I-M3: a^3
  proportional to sinh (not sinh^2), derivatives proved, claimed to satisfy Einstein's equation on (tb, inf): fails at
  the 00 component (ring residual -3β²K² + 24πGρ - 24πGρ S ≠ 0) and leaves the ii components unsolved.

## Files and reproduction

`FPC1_A13.lean`, `mutate/FPC1_A13_MUTATE_M1/M2/M3.lean`, `fpc1_a13_axioms.out`, `fpc1_a13_mutate.out`,
`build_a13.sh` (`bash build_a13.sh <temp dir>` rebuilds FPC1, FPC1_A1, FPC1_A13 from source, LEAN_NUM_THREADS=2).

## Departures

- `T8BackgroundOn` writes H(t) as a'(t)/a(t) and the constant ρL as E.ρL 0 directly (no `Background` value is built
  on I); this is what `toBackground` unfolds to in `T8Holds`.
- The criteria listed `I.OrdConnected` or `IsPreconnected I`; `IsPreconnected I` is used.
- Added beyond the criteria (at the lead's request): the named closed-form witness lemmas listed under I4, and
  `T8_background_matter`. `bianchi_on` carries `set_option linter.unnecessarySeqFocus false` (its tactic is copied
  from ELV1's `bianchi_frw`).
- No existing file was edited; `CHAIN.md`, `CLOSED_CHAIN.md`, `DEPARTURES.md` are left for the lead to merge.
  `FPC1_CLOSED.lean`'s `ClosedPremises` still carries the global `E`; re-wiring the master theorem to
  `EinsteinFRWOn` is not done here.
