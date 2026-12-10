# FPC1 addendum A16 ("FULL") — frozen criteria: one master theorem with the background on an interval

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.
Written and committed alone, before any Lean file, number or output of this addendum.

## Question
A7's master `closed_chain` has a background premise only a universe without positive matter density meets (A13
`no_global_matter`). Can one master theorem over one premise structure carry the background on an interval (A13), the
non-Lambda content of Einstein's equation as the baryons plus the clock's own conserved charge (A14 / A10), the
static sector of A15, A12's Jeans relation, and a witness WITH matter for each footing?

## Targets (`FPC1_FULL.lean`, namespace `FPC1Full`, imports FPC1_FS, FPC1_A13, FPC1_A14, FPC1_A12)
- U1 `FullPremises extends FPC1FS.StaticPremises`, adding only: I (open, preconnected, 0 in I); a, a', a'', rho_L,
  rho_L' with derivative facts and a > 0 on I, a 0 = 1; baryons B0 > 0, nb, nb a^3 = B0 on I; the clock tau, v, v'
  with derivative facts on I, a stiffness muc > 0, A10's clock equation ELtau (Lred (fq muc (4 pi G))) a tau = 0 on
  I; the share as an initial condition a 0^3 nF(...) 0 = X B0; Einstein's equation on I in ELV1's form with density
  rho_L + (B0/a^3 + X B0/a^3), pressure -rho_L. No EinsteinFRW / EinsteinFRWOn field, no conservation field, no matter
  density other than nb.
- U2 `background F : EinsteinFRWOn F.I ...` CONSTRUCTED (n := B0/a^3, its derivative and matter_conserved proved);
  `BackgroundHolds F := T8BackgroundOn F.toFirstPrinciples (background F)` proved.
- U3 `ClockFRWHolds F`: charge a^3 n = X B0 on I; clock density / baryon density = X on I (value from the initial
  condition, not derived); continuity of the clock's energy and pressure; exact content minus the dust content
  = K (X B0)^2/(2 muc^2)/a^6 in density and pressure, K = 4 pi G (Einstein's equation drops the stiff remainder).
- U4 `StaticAll F`: StaticHolds of every carrier, A15's sphere_holds and held_class_holds; BHHolds for any
  black-hole premises over a carrier (a separate theorem `full_chain_bh` allowed).
- U5 `SeamHolds`: A15 `one_stiffness_seam` at the background's own stiffness muc (stated, not solved; rule 6 an input).
- U6 `JeansHolds F`: A12 `jeans_derived` at K = 4 pi G, mu = muc (other symbols universally quantified with its own
  hypotheses) and `rate_half_at_mu`.
- U7 `full_chain F : BackgroundHolds F ∧ ClockFRWHolds F ∧ StaticAll F ∧ (∀ E0, SeamHolds ..) ∧ JeansHolds F`;
  `full_extends_closed` (A15 `static_of_closed`: nothing proved before is lost).
- U8 `full_consistent f : ∃ F, F.footing = f ∧ 0 < F.B0 ∧ ∃ tb < 0, F.I = Set.Ioi tb`, built from A15's static witness,
  A13's `witness`, nb = m/a^3, and the explicit clock v = 1 + c0/sinh^2(beta (t - tb)),
  tau = t - (c0/beta) coth(beta (t - tb)), c0 = K N0 rho/(mu^2 M), N0 = X m; share tie checked at t = 0.
  `full_chain_nonvacuous`. Say whether the witness's X is positive.
- Twins under `mutate/` (each FAILS on the planted claim, not an import): U-M1 FullPremises without baryon
  conservation, background still built; U-M2 one positive stiffness for the background's cold sector and a static
  sector with zero held-clock density on a shell; U-M3 the share constant at a value other than X.
  Output `fpc1_full_mutate.out`.
- `#print axioms` of every declaration -> `fpc1_full_axioms.out` (propext, Classical.choice, Quot.sound only;
  sorryAx = NOT PROVED; no sorry / axiom / native_decide). `#print FPC1Full.FullPremises` and parents ->
  `fpc1_full_premises.out`. Documents: `RESULT_FULL.md`, `FULL_CHAIN.md` (ledger table with counts beside A7's 82);
  append-only blocks in CHAIN.md, CLOSED_CHAIN.md, DEPARTURES.md.

## The word (frozen)
**FULL CHAIN CLOSED (CONDITIONAL, with a matter witness)** iff U1 to U8 hold with standard axioms, 0 sorryAx, twins
failing. Otherwise **PARTIAL**, with the exact list of what holds and what does not (if the explicit clock cannot be
closed in Lean, U1 to U7 plus the witness without the clock fields, word PARTIAL, missing items named).
