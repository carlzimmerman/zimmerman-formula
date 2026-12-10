# FPC1 final assembly A16 ("FULL") — RESULT

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.
Criteria: `FROZEN_CRITERIA_FULL.md` (committed alone first). Lean: `FPC1_FULL.lean` (namespace `FPC1Full`, imports
FPC1_FS, FPC1_A13, FPC1_A14, FPC1_A12). Reader's document: `FULL_CHAIN.md`. Build: `build_full.sh`.

## The word

**FULL CHAIN CLOSED (CONDITIONAL, with a matter witness).** U1 to U8 hold. 30 declarations, axioms propext /
Classical.choice / Quot.sound only, 0 sorryAx, no `sorry` / `axiom` / `native_decide`, 0 errors / warnings
(`fpc1_full_axioms.out`). The three twins fail on their planted claims (`fpc1_full_mutate.out`). The witness's
share is the footing's own measured X = 5.41 > 0, so the clock in it is not trivial (charge X m > 0).

## What is proved

- U1 `FullPremises extends FPC1FS.StaticPremises` with 28 own fields: I (open, preconnected, 0 in I); a, a', a'',
  rho_L, rho_L' with derivative facts, a > 0 on I, a 0 = 1; B0 > 0, nb, `baryons : ∀ t ∈ I, nb t * a t ^ 3 = B0`;
  tau, v, v' with derivative facts on I; mu_c > 0; `clock_eq : ∀ t ∈ I, ELtau (Lred (fq μc (4πG))) a tau t = 0`;
  `share0 : a 0 ^ 3 * nF (fq μc (4πG)) a tau 0 = X * B0`; `efe` on the slab y 0 ∈ I in ELV1's form, density
  rho_L + (B0/a^3 + X B0/a^3), pressure -rho_L. Ledger in `FULL_CHAIN.md` (73 fields; A7 had 82).
- U2 `background F : EinsteinFRWOn F.I F.G F.H0 F.X` built (n := B0/a^3; dn, matter_conserved from A14);
  `background_holds : BackgroundHolds F` (= A13 `T8BackgroundOn`, by A13 `T8_background_on`).
- U3 `clock_frw_holds : ClockFRWHolds F`, K = 4 pi G: (i) nb = B0/a^3 = the background's n on I; (ii) a^3 n = X B0
  on I (`charge_eq`: A14 `charge_const_I` + `share0`); (iii) n/nb = X on I (A14 `share_const_I`); (iv) continuity
  (A14 `continuity_I`); (v) baryons + the clock's full content conserved (A14 `clock_conserved_full_I`); (vi) eps and
  p (A14 `quad_*_scaling_I`); (vii) exact content - dust content = K (X B0)^2/(2 mu_c^2)/a^6 in density and in pressure
  (A14 `exact_content_remainder_I`). Einstein's equation is taken with that stiff remainder dropped.
- U4 `static_all : StaticAll F` (for every slot E0: A15 `static_chain`, `sphere_holds`, `held_class_holds`);
  `full_chain_bh F E0 B : StaticHolds (carrier ..) ∧ FPC1BH.BHHolds (carrier ..) B`.
- U5 `seam_holds F E0 : SeamHolds F.toStaticPremises E0 F.μc` (A15 `one_stiffness_seam` at mu_c);
  `fq_same : FPC1A10.fq = FPC1A11.fq` (rfl) makes the seam's cold term the background's.
- U6 `jeans_holds : JeansHolds F`: A12 `jeans_derived` at K = 4 pi G, mu = mu_c, every other symbol quantified with
  A12's own hypotheses; `rate_half_at_mu` and `jeans_locked` at the same K, mu.
- U7 `full_chain F : BackgroundHolds F ∧ ClockFRWHolds F ∧ StaticAll F ∧ (∀ E0 : EinsteinFRW F.G F.H0 F.X,
  SeamHolds F.toStaticPremises E0 F.μc) ∧ JeansHolds F ∧ ScopeHolds`; `full_extends_closed P : StaticHolds P ∧
  T8Background P` for every A7 `ClosedPremises` (A15 `closed_iff_static_background` on A7 `closed_chain`);
  `full_static_of_closed` (A15 `static_of_closed`).
- U8 `fullWitness SP hρ hm hμ`: I = Ioi tb (tb = A13's `tbw` < 0), A13's dust + Lambda scale factor
  a^3 = (M/rho) sinh^2(beta (t - tb)), M = (1 + X) m, rho_L = rho, B0 = m, nb = m/a^3, mu_c = mu; the clock
  v = 1 + c0/sinh^2(beta (t - tb)), tau = t - (c0/beta) cosh/sinh(beta (t - tb)), c0 = K X m rho/(mu^2 M)
  (`hasDerivAt_tauw`, `hasDerivAt_vw`); `charge_w`: a^3 f'(v) = X m on (tb, inf); `clock_eq_w`: the tau equation
  holds there; `share0` from `charge_w` at t = 0; `efe` is A13's `witness` field. `fullWitness_fields` names them.
  `full_consistent f : ∃ F, F.footing = f ∧ 0 < F.B0 ∧ 0 < F.X ∧ ∃ tb < 0, F.I = Ioi tb` (rho = m = mu_c = 1);
  `full_chain_nonvacuous f`: such F with the whole `full_chain` conclusion and, for every slot, A8's witness hole.

## Twins (`fpc1_full_mutate.out`, each imports the built FPC1_FULL olean; the import succeeds)

- U-M1: `FullPremisesM1` = `FullPremises` without `baryons`; `backgroundM1` built exactly as `background` (compiles);
  planted claim the background's matter density equals nb on I: exit 1, linarith fails (B0 < a^3 nb not excluded).
- U-M2: one positive mu_c with the background's charge X B0 (from `clock_frw_holds`) AND zero held-clock density on
  the shell [1, 2] of the constructed sphere, through A11 L5 as `held_class_holds` does: exit 1, mu_c = 0 not provable.
- U-M3: share n/nb = X + 1 on I via `clock_frw_holds`: exit 1, linarith fails on X = X + 1.

## Not done / outside

Nothing in U1 to U8 is missing. Outside the implication: the gate card; 3-D existence and DRV1's five OPEN rows; the
falling / held join (OPEN); the stiff remainder in Einstein's equation (dropped, stated); the cited covariant
reductions (static, minisuperspace, 1+1 weak field, the hole's reduced equations); A15's carrier still carries A7's
global slot, which its static conclusion does not read; witness numbers are placeholders.

## Fixed paragraph

This is a closed implication chain, not a derivation of its premises. The vacuum postulate is equivalent to
kappa = 1/2. 5.41 and L* are measured. Rules 5 and 6 are inputs, and action (A) cannot produce rule 6's condition
(A5, A8, A15). kappa = 1/2, 5.41 and L* stay FITTED on the gate card. The gate card itself (data comparison) is
outside the Lean.

## Departures

- DU-1 Additions beyond the targets: `K_pos`, `fq_same`, `charge_eq`, `full_static_of_closed`, `fullWitness_fields`;
  in `ClockFRWHolds` the conjuncts (i) nb = the background's n, (v) full conservation, (vi) eps / p; in `JeansHolds`
  A12's `jeans_locked`; `ScopeHolds` (A7's scope block) as the last conjunct of `full_chain`; `0 < F.X` in
  `full_consistent`.
- DU-2 BHHolds is the separate theorem `full_chain_bh` (the brief allowed it); `full_chain_nonvacuous` carries it
  with A8's `bhWitness`.
- DU-3 The background's matter density is B0/a^3, read off Einstein's equation's content; its identity with the
  baryon density nb uses `baryons` (twin U-M1 shows this is where the field is needed). The background itself does
  not use `baryons`.
- DU-4 The seam (A15) is stated with A11's `fq`; A10's `fq` (the background's) is the same function (`fq_same`, rfl).
- DU-5 The witness's clock rate is written v = 1 + c0/sinh^2 directly (not 1 + K N0/(mu^2 a^3)); `charge_w` shows
  the two agree through A13's `aw_cube`. The static witness (A15) and the background witness (A13) share G, H0, X, a0
  only; the sphere's density is not the background's.
- DU-6 rho_L is a free function on I with a derivative field (A13's form); its constancy is a theorem.
- No existing file was edited; `CHAIN.md`, `CLOSED_CHAIN.md`, `DEPARTURES.md` received append-only blocks.
