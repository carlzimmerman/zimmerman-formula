# FPC1 addendum A15 ("FS") — the static sector reassembled

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.
Criteria: `FROZEN_CRITERIA_FS.md` (committed alone first). Lean: `FPC1_FS.lean` (namespace `FPC1FS`). Build: `build_fs.sh`.

## The word

**STATIC SECTOR REASSEMBLED (CONDITIONAL).** S1 to S7 hold. 41 declarations, axioms propext / Classical.choice /
Quot.sound only, 0 sorryAx, no `sorry` / `axiom` / `native_decide`, 0 errors / warnings (`fpc1_fs_axioms.out`). The three
twins fail on their planted claims (`fpc1_fs_mutate.out`). CONDITIONAL: true given the premises in the ledger below.

## What is proved (exact hypotheses)

- S1 `StaticPremises extends FirstPrinciples`: rho, `ρ_cont : Continuous ρ`, `ρ_nonneg : ∀ s, 0 ≤ s → 0 ≤ ρ s`,
  `ρ_supp : SuppAtZero ρ`, C, Lambda, dPhi, `noSlip : P12NoSlip (deriv (phiOf a0 (4πG) 0 ρ)) dΦ`, m, m_pos, m_lt_one,
  clock, clock_smooth. No background, SphData, ActionStatic, ColdTermAbsent or M_pos field.
- S2 `carrier SP E0 := closedPremises_of_density_fp SP.toFirstPrinciples E0 SP.C SP.Λ SP.ρ ...` (A9).
  `StaticHolds P := T8Static P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds`.
  `T8_split P : T8Holds P ↔ T8Static P ∧ T8Background P` (both directions, nothing dropped);
  `closed_iff_static_background`; `static_of_closed` (projection from `closed_chain`, nothing re-proved);
  `static_chain SP : ∀ E0, StaticHolds (carrier SP E0)`; `static_indep SP E1 E2 : ... ↔ ...` is `Iff.rfl` (the static
  conclusion is definitionally the same proposition for any two backgrounds); `carrier_exists` (A1
  `EinsteinFRW.consistent`) and `static_chain_nonempty`.
  Moved OUT of `StaticHolds` because they read the background (`T8Background`): T6 item (8) dust dilution n = n0/a^3,
  item (9) the expansion H^2/H0^2; (E) Friedmann and rho_L constant; (A0) a0 tie constant in time, the canonical a0
  equal to the tie at every t, rho_crit(H(t)) = total density. These stay with A13 and the final assembly.
- S3 `sphere_holds SP E0`: S.ρ = ρ on r > 0; S.φ = `phiOf a0 (4πG) 0 ρ`; S.M = `Menc 0 ρ` = int_0^r 4 pi s^2 rho;
  phi' = `root a0 (gNof (4πG) 0 ρ r)`; M > 0 on r > 0 (A9 `M_pos_of_sph`); cold term absent; uniqueness: every
  `S2 : SphData (carrier SP E0).A` with the cold term absent, S2.ρ = ρ on r > 0 and S2.M - S.M -> 0 at 0+ has the same
  phi' on r > 0 (A9 `E4_unique`, same hypotheses).
- S4 `pot_strictMono`: the constructed potential is strictly increasing on (0, inf) (`strictMonoOn_of_deriv_pos`, the
  mean value theorem, with phi' = A9's g > 0). `held_class_holds`: for 0 < r1 < r2: (i) for every mu, K != 0, C > 0,
  the record's quadratic term `fq μ K` has zero held-clock density on [r1, r2] iff mu = 0 (A11 L5); (ii) for every f
  and C > 0, zero density on [r1, r2] iff f' = 0 on [Q(r2), Q(r1)], endpoint ratio exp|Delta Phi| > 1 (A11 L3);
  (iii) f' non-decreasing on Q > 0, C > 0, 0 < r <= re: n(re) <= n(r) (A11 L4 dense side); (iv) one-sided f: n(r) = 0
  iff Q(re) exp(Phi(re) - Phi(r)) <= Qd, with Phi(re) - Phi(r) >= 0 (A11 L4).
- S5 `one_stiffness_seam SP E0 μc (hμc : 0 < μc)`: (a) μc ≠ carrier's μK (= 0, `carrier_μK : rfl`); 4πG ≠ 0 from
  G > 0 (`K_ne_zero`) and the carrier's K = 4πG; (b) for every 0 < r1 < r2 and C > 0 there is r in [r1, r2] with
  `dens (fq μc (4πG)) C pot r ≠ 0`; at the carrier's stiffness the density is 0 at every r and C; (c) A8
  `no_third_static_option` with K the carrier's, A5 `L5_cold_iff_muK_zero` for every SphData of the carrier's action,
  and the carrier's cold term absent. The static sector holds at stiffness 0, a cold sector that exists on a held
  clock needs a positive stiffness, and on a held clock these cannot be one constant. A limit, not a derivation of
  rule 6.
- S6 `static_chain_bh SP E0 B : StaticHolds (carrier SP E0) ∧ FPC1BH.BHHolds (carrier SP E0) B`.
- `static_sector SP E0`: S2, S3, S4 and S5 for every μc > 0 in one statement.
- S7 `static_consistent f : ∃ SP, SP.footing = f` (FPC1 `T6_consistent`'s principles, placeholder numbers, rho = 1,
  C = Lambda = 0, m = 1/2, A6's `f0`); `static_full f`: such SP, a background slot E0, and StaticHolds, SphereHolds,
  HeldClassHolds, SeamHolds at μc = 1, and S6 with A8's `bhWitness`.

## Premise ledger (machine-derived: `fpc1_fs_premises.out`; 36 top-level + 9 nested = 45 fields)

| type | fields | n |
|---|---|---|
| PRINCIPLE | cap, μq, Fq, Fq_deriv, vac, a0 (inherited); C, Λ (A9's free constants of L_static) | 8 |
| RULE | m (screen key, Yukawa form) | 1 |
| MEASURED | G, c, H0, ΩΛ, X, X_measured (5.41), Lstar, footing (a convention) | 8 |
| CITED STEP | noSlip (P12, for the constructed potential) | 1 |
| EXISTENCE / REGULARITY | hG, hc, hH0, hΩΛ, X_nonneg, Lstar_pos, a0_pos, Fq_cont, Fq_zero (inherited); ρ, ρ_cont, ρ_nonneg, ρ_supp, dΦ, m_pos, m_lt_one, clock, clock_smooth | 18 |

Nested (EXISTENCE / REGULARITY): `FPC1A6.Fld` 6, `FPC1A6.SmF` 3. Totals: PRINCIPLE 8, RULE 1, MEASURED 8,
CITED STEP 1, EXISTENCE / REGULARITY 27 (A7: 15 / 2 / 8 / 2 / 55, 82 fields).

A7 fields that are no longer premises: `E` (with its 17 nested fields; outside the static sector), `A` (8 nested:
a0 and K fixed by `Aof`, mu_K := 0 by `Aof`, positivity proved; C and Lambda survive as SP fields), `a0_tie`, `K_tie`
(rfl by construction), `S` (10 nested; built by `sphOf`), `cold` (proved, `sphOf_cold`), `M_pos` (proved,
`Menc_pos` / `M_pos_of_sph`), `ρ_nonneg` on r > 0 (replaced by the premise on the input density on [0, inf)).
New premises: ρ, ρ_cont, ρ_supp (A9's hypotheses), C, Λ.

Content carried by definitions, named so nothing is hidden: RULE 6 = A9's `Aof` (mu_K := 0); A11's held clock
Q = C exp(-Phi) (`Qh`, exponential weak-field form, uniform rate), n = f'(Q) (`dens`), the record's quadratic
f = mu^2 (Q - 1)^2/(2K) (`fq`); A9's `phiOf` normalised phi(1) = 0 (the offset is absorbed by C > 0); everything A7
lists (P14 step, P15, P16, P13 and the Foster-Jacobson formulas, the reduction (A) -> L_static, psi = -ln Q).

## Twins (`fpc1_fs_mutate.out`, each exit 1 on the planted claim)

- FS-M1: mu = 1 with zero held-clock density on the shell [1, 2] of the constructed sphere, through A11 L5 as
  `held_class_holds` does: stops at `1 = 0` (unsolved goal False).
- FS-M2: a carrier from `StaticPremises` without `ρ_supp` and M0 = 0: `SuppAtZero` from continuity and rho >= 0 alone
  fails (linarith), and the central-mass route `0 < 0` fails.
- FS-M3: `static_chain` for a carrier whose action is `Aof` with mu_K = 1: A9's hypothesis mu_K = 0 does not close.

## Fixed paragraph

This is an implication from the listed premises, not a derivation of them. The vacuum postulate is equivalent to
kappa = 1/2. 5.41 and L* are measured. Rules 5 and 6 are inputs; rule 6 enters as the carrier's stiffness 0, and S5
proves that a held clock cannot have that and a cold sector with one constant. kappa = 1/2, 5.41 and L* stay FITTED.
The gate card is outside the Lean. The background is the business of A13 and the final assembly.

## Not done / outside

- The background: `carrier` still needs an `EinsteinFRW` value for its slot; the only one at hand (A1, de Sitter) has
  no matter. `static_indep` shows the static conclusion does not depend on which one; the background conjuncts are in
  `T8Background`, untouched here.
- S4 / S5 are on A11's uniform-rate held clock with a cold term that is a function of Q alone; no second variable,
  non-static clock or phase change; the falling / held join stays OPEN (A8).
- The 3-D field, solver numerics and DRV1's five OPEN rows are not used, as in A7.

## Departures

- `FROZEN_CRITERIA_FS.md` has 51 lines, one over the requested limit of 50; it was committed before this was noticed
  and is not amended (no history rewrite).
- Additions beyond the targets: `T8_split` and `closed_iff_static_background` (show the split drops nothing), the
  one-sided item (iv) in S4, and in S5 the zero density at the carrier's stiffness and the carrier's absent cold term.
- rho is typed EXISTENCE / REGULARITY, as A7 typed `SphData.ρ`; it is the system's input density.
- The witness background is A1's de Sitter (n = 0); allowed because the static conclusion does not read it.
