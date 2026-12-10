# FPC1 closing addendum A7 ("CLOSED") — frozen criteria

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings never pooled. The cold component is cold dark energy.
Written and committed alone, before any Lean file, number or output of this addendum.

## Question
Can the lane's pieces (FPC1, A1, A2, A5, A6; A3 and A4 cited only) be assembled into ONE Lean master theorem with ONE
premise structure, so that every link of CHAIN.md's chain is either a conjunct of a machine-checked theorem or a named
premise field, nothing is left open inside the implication, and nothing is claimed that is not proved?

## Targets (file `FPC1_CLOSED.lean`, imports FPC1, FPC1_A1, FPC1_A2, FPC1_A5, FPC1_A6 only)
- M1 `structure ClosedPremises`: every premise of the master. FirstPrinciples data; EinsteinFRW data; the action's
  static data (ActionStatic) with spherical data (SphData) and `ColdTermAbsent`, tied to the FirstPrinciples by fields
  (a0 equal; K = 4 pi G); the Yukawa slope m in (0, 1); smooth clock fields (A6 `SmF`); the static sphere's
  positivity; the lensing potential with P12 no slip. A static sphere may be a field, or built from the action's sphere
  by a proved construction; any identification that is not proved is a named field. Nothing else enters the master
  except universally quantified test objects (r, t, M, gN, N, a P16 joint, PN coefficients, dispersion amplitudes).
- M2 `theorem closed_chain (P : ClosedPremises)`: one conjunction of (a) `T8_full_chain`'s whole conclusion;
  (b) `chain_screen_yukawa` at P's L* and m; (c) `L5_link` (AQUAL with muB, the law, the cap) and the agreement of that
  law with the cap-sphere's law at the same a0; (d) A6 `xi_conservation_covariant` and the attractive sign
  (`dust_euler_sq_plus`, `jeans_iff_sq_plus` with s_q = +1); (e) kappa = 1/2 from the vacuum postulate and `T4_iff`.
  Proved by the lane's theorems; nothing re-proved.
- M3 `Nonempty ClosedPremises` by ONE explicit joint witness (per footing). Separate witnesses do not count.
- M4 section "not derived": `T7a_kappa_free`, `T7b_X_Lstar_free`, `FPC1A2.Lstar_free`, `FPC1A5.L5_P16_not_enough`,
  `FPC1A5.L5_cold_iff_muK_zero`, restated under one name each.
- M5 (stretch, optional): JSS1's first-order reduction, theta EL = d_t(rho + P_x) + d_x(theta_x (rho + P_x)) up to
  sign, by jet-slot discipline. If not quick: CITED, said so.
- Ledger: `#print ClosedPremises` and each nested structure into `fpc1_closed_premises.out`; every field typed as
  PRINCIPLE, RULE, MEASURED, CITED STEP, or EXISTENCE / REGULARITY in CLOSED_CHAIN.md, exactly those fields.
- `#print axioms` for every theorem into `fpc1_closed_axioms.out`: propext, Classical.choice, Quot.sound only.
  `sorryAx` = NOT PROVED. No `sorry`, `axiom`, `native_decide`.
- MUTATE (each must FAIL to compile; `fpc1_closed_mutate.out`): C-M1 the master with `ColdTermAbsent` removed;
  C-M2 the vacuum postulate removed, kappa = 1/2 still concluded; C-M3 the attractive dust equation concluded for the
  slipped composite (s_t, s_q) = (-1, -1).

## The word (frozen)
**CHAIN CLOSED (CONDITIONAL)** iff: M1, M2 compile with standard axioms and 0 sorryAx; M3 gives one joint witness;
the three twins fail; and every link listed in CHAIN.md's chain is either a conjunct of `closed_chain` or a field in
the ledger. Otherwise **NOT CLOSED**, naming the missing item (M3 partial -> "NOT CLOSED (consistency partial)").

Fixed paragraph, in the result either way: this is a closed implication chain, not a derivation of its premises; the
vacuum postulate is equivalent to kappa = 1/2; 5.41 and L* are measured; rules 5 and 6 are inputs and action (A)
cannot produce rule 6's condition (A5); kappa = 1/2, 5.41 and L* stay FITTED on the gate card; the gate card itself
(data comparison) is outside the Lean.

Also listed: the five OPEN rows of the DRV1 spine (S2b, S10c-disc, S12d, S13d, S14b) with their residual text and
whether the master depends on each. No DRV1 row is relabelled. No lane file, lakefile or other folder is edited.
