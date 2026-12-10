# FPC1 addendum A15 ("FS") — frozen criteria: the static sector reassembled

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.
Written and committed alone, before any Lean file, number or output of this addendum.

## Question
`ClosedPremises` carries a global background `E : EinsteinFRW` that only a universe without positive matter density
satisfies (A13 restates it on an interval). Can the static sector be stated so it does not depend on that slot, with
the static sphere CONSTRUCTED from the density (A9) instead of assumed, and with the held-clock class (A11) and the
one-stiffness seam stated on the constructed sphere?

## Targets (`FPC1_FS.lean`, namespace `FPC1FS`, imports FPC1_A9, FPC1_A11, FPC1_BH and specific Mathlib modules)
- S1 `StaticPremises extends FirstPrinciples` with only: rho, its continuity, rho >= 0 on [0, inf), A9's
  `SuppAtZero`; A9's free constants C, Lambda of `Aof`; dPhi and no slip for the constructed potential; m, m_pos,
  m_lt_one; clock, clock_smooth. No background, no SphData, no ActionStatic, no ColdTermAbsent, no M_pos field.
- S2 `carrier SP E0 : ClosedPremises` through A9's `closedPremises_of_density_fp`; `StaticHolds` = every conjunct
  of `closed_chain`'s conclusion that does not read the background (Screen, ActionLaw, Clock, Kappa, Scope and the
  static conjuncts of T8Holds / T6Holds, restated as their own Props and obtained by projection);
  `static_chain SP : ∀ E0, StaticHolds (carrier SP E0)`; `static_indep` (ideally `Iff.rfl`; a conjunct that reads
  the background is moved out and listed, never hidden); a carrier exists (`EinsteinFRW.consistent`).
- S3 the carrier's sphere has density rho on r > 0, potential and enclosed mass are A9's constructions, M > 0 on
  r > 0, and `E4_unique` under A9's hypotheses.
- S4 the constructed potential is strictly increasing on (0, inf) (derivative g > 0 from A9, monotonicity by the mean
  value theorem); on every shell 0 < r1 < r2, C > 0, K != 0: quadratic cold term absent on the held clock iff mu = 0
  (A11 L5); any f: absent iff f' = 0 on the spanned rate interval (A11 L3); dense side between two radii (A11 L4).
- S5 `one_stiffness_seam SP E0 muc (0 < muc)`: (a) muc != carrier's mu_K (= 0 by construction); (b) every shell and
  every C > 0 has a point with non-zero held-clock density at stiffness muc, K := 4 pi G, K != 0 proved from the
  principles; (c) A8 `no_third_static_option` and A5 `L5_cold_iff_muK_zero` for the carrier. A limit, not a
  derivation of rule 6.
- S6 `static_chain_bh SP E0 B`: StaticHolds and A8's BHHolds.
- S7 `static_consistent f : ∃ SP, SP.footing = f`, and the full conclusion (S2, S3, S5 at muc = 1, S6 with A8's
  witness hole) for it.
- Twins under `mutate/`, each must FAIL on the planted claim (not an import error): FS-M1 positive stiffness with
  zero held-clock density on a whole shell of the constructed sphere; FS-M2 a carrier built without SuppAtZero and
  without a central mass; FS-M3 `static_chain` claimed for a carrier whose action has stiffness 1. Output
  `fpc1_fs_mutate.out`.
- `#print axioms` of every declaration -> `fpc1_fs_axioms.out` (propext, Classical.choice, Quot.sound only; sorryAx =
  NOT PROVED; no sorry / axiom / native_decide). `#print FPC1FS.StaticPremises` -> `fpc1_fs_premises.out`; a ledger
  of every field (own and inherited) typed as CLOSED_CHAIN.md types them, with the count and the A7 fields that are
  no longer premises.

## The word (frozen)
**STATIC SECTOR REASSEMBLED (CONDITIONAL)** iff S1 to S7 hold with standard axioms, 0 sorryAx, twins failing.
Otherwise **PARTIAL**, with the exact list of what holds and what does not.

Fixed paragraph, in the result either way: this is an implication from the listed premises, not a derivation of them;
the vacuum postulate is equivalent to kappa = 1/2; 5.41 and L* are measured; rules 5 and 6 are inputs, rule 6 enters
as the carrier's stiffness 0, and S5 proves that a held clock cannot have that and a cold sector with one constant;
kappa = 1/2, 5.41 and L* stay FITTED; the gate card is outside the Lean; the background is the business of A13 and
the final assembly.
