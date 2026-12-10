# FPC1 A7 (CLOSED) RESULT

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Criteria `FROZEN_CRITERIA_CLOSED.md`; deliverable page `CLOSED_CHAIN.md`.

## Word

**CHAIN CLOSED (CONDITIONAL).** M1 and M2 compile with propext / Classical.choice / Quot.sound only and 0 sorryAx;
M3 gives one joint witness per footing; the three twins fail; every CHAIN.md link is a conjunct of `closed_chain` or a
ledger field (link map in CLOSED_CHAIN.md).

## Counts

- `FPC1_CLOSED.lean` (namespace `FPC1Closed`, imports FPC1, FPC1_A1, FPC1_A2, FPC1_A5, FPC1_A6 only): 27 declarations
  with `#print axioms` (theorems + the built sphere + the witness data), all standard axioms; build log 0 errors,
  0 warnings.
- `ClosedPremises`: 38 top-level fields + 44 nested (EinsteinFRW 17, ActionStatic 8, SphData 10, Fld 6, SmF 3) = 82.
  By type: PRINCIPLE 15, RULE 2, MEASURED 8, CITED STEP 2, EXISTENCE / REGULARITY 55.
- `closed_chain P : T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds`.
- M3: `closed_consistent f : ∃ P : ClosedPremises, P.footing = f` (one structure instance with every field);
  `closed_nonempty`; `closed_chain_nonvacuous`.
- M4: `ND_kappa_free`, `ND_X_Lstar_free`, `ND_Lstar_yukawa_free`, `ND_P16_not_enough`, `ND_cold_iff_muK_zero`,
  `ND_premises_muK_zero`.
- M5 (stretch): PROVED, `theta_EL`: JSS1's theta EL = d_t(rho + P_x) + d_x(theta_x (rho + P_x)), sign +.

## Twins (`fpc1_closed_mutate.out`, each exit 1)

- C-M1 (no `ColdTermAbsent`): unsolved goal mu_K = 0 or Phi + C = 0.
- C-M2 (no vacuum postulate, kappa = 1/2 concluded): unsolved goal, the vacuum postulate's existential.
- C-M3 (attractive dust equation for the slipped composite (-1, -1)): unsolved goal (A6 gives Phi_x - psi_x).

## Departures (also appended to DEPARTURES.md)

- DC-1: the static sphere is not a separate field. `ClosedPremises.capSphere` builds T6 / T8's `CapSphere` from the
  action's `SphData` with `cold`, `a0_tie`, `K_tie` and two positivity fields (`cap_EL` bridges A5's AQUAL equation to
  T6's derivative form). So the tie "the action's sphere and the cap sphere are the same solution" is a construction,
  not a premise, and P2 is a theorem of (A)'s static sector here. This removes a premise; no target is weakened.
- DC-2: a sixth block `ScopeHolds` (P-independent) carries links 9 and 10, A1-T5, A5's L4 sizes and M5, so that every
  CHAIN.md link sits inside the one master.
- DC-3: `lake env` resets LEAN_PATH, so `lake env lean` with a scratch path silently used a copy of `FPC1.olean` that
  another session left in the shared build directory (byte-identical to ours, checked with cmp; not touched). The
  lane files and the closing file are built by the lean binary with LEAN_PATH = scratch + lake's path
  (`build_closed.sh`).
- DC-4: the P14 step, rules 5 and 6's joint, the clock map and the Foster-Jacobson formulas enter as DRV1 definitions
  or as hypotheses inside the conclusion (as in T8), not as fields; they are named in the ledger's last paragraph.
- DC-5: the slope m is typed RULE (the screen key's Yukawa form, set by the host field per SKY1); a0 is typed with
  the vacuum postulate (the scale it fixes).
- DC-6: the witness is placeholder data (de Sitter background with n = 0; unit-gradient sphere; A6's polynomial clock
  fields). `A.Λ`, `A.C` and the clock fields are not tied to the background or the sphere.

## Fixed paragraph

This is a closed implication chain, not a derivation of its premises. The vacuum postulate is equivalent to
kappa = 1/2. 5.41 and L* are measured. Rules 5 and 6 are inputs, and action (A) cannot produce rule 6's condition
(A5). kappa = 1/2, 5.41 and L* stay FITTED on the gate card. The gate card itself (data comparison) is outside the Lean.
