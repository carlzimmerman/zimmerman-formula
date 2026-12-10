# FPC1 final assembly A16 ("FULL") — the full chain, with the background on an interval

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings never pooled. The cold component is cold dark energy.
Criteria: `FROZEN_CRITERIA_FULL.md` (committed alone first). Lean: `FPC1_FULL.lean` (namespace `FPC1Full`).
For a universe with matter this document supersedes `CLOSED_CHAIN.md`, whose background premise only a universe
without positive matter density can meet (A13 `no_global_matter`).

## The word

**FULL CHAIN CLOSED (CONDITIONAL, with a matter witness).** U1 to U8 hold. 30 declarations, axioms propext /
Classical.choice / Quot.sound only, 0 sorryAx, no `sorry` / `axiom` / `native_decide`, 0 errors or warnings
(`fpc1_full_axioms.out`); twins U-M1/M2/M3 fail on their planted claims (`fpc1_full_mutate.out`). CONDITIONAL: true
given the premises below, nothing more.

The master theorem:

    theorem full_chain (F : FullPremises) :
        BackgroundHolds F ∧ ClockFRWHolds F ∧ StaticAll F ∧
          (∀ E0 : EinsteinFRW F.G F.H0 F.X, SeamHolds F.toStaticPremises E0 F.μc) ∧ JeansHolds F ∧ ScopeHolds

with `full_chain_bh F E0 B` (A8's `BHHolds` for any black-hole premises over the static carrier),
`full_extends_closed P : StaticHolds P ∧ T8Background P` for every A7 `ClosedPremises` (nothing proved before is
lost), and `full_chain_nonvacuous f` (per footing, with matter, X = 5.41 > 0, an explicit clock).

## Block 1: premises (one structure, `FPC1Full.FullPremises extends FPC1FS.StaticPremises`)

Machine-derived: `fpc1_full_premises.out`. 64 top-level fields (28 own + 36 inherited from A15) + 9 nested = 73.

| type | own fields (28) | n | inherited from A15 (36 + 9 nested) | n |
|---|---|---|---|---|
| PRINCIPLE | efe (Einstein's equation on I, ELV1's form, content rho_L + B0/a^3 + X B0/a^3, pressure -rho_L); baryons (n_b a^3 = B0 on I); μc (the clock's stiffness); clock_eq (A10's tau equation of the reduced action, f = mu_c^2 (Q-1)^2/(2K), K = 4 pi G) | 4 | cap, μq, Fq, Fq_deriv, vac, a0; C, Λ | 8 |
| RULE | | 0 | m (screen key, Yukawa form) | 1 |
| MEASURED | B0 (baryon content); share0 (initial condition a(0)^3 n(0) = X B0) | 2 | G, c, H0, ΩΛ, X, X_measured (5.41), Lstar, footing | 8 |
| CITED STEP | | 0 | noSlip (P12, constructed potential) | 1 |
| EXISTENCE / REGULARITY | I, I_open, I_conn, zero_mem; a, a', a'', ρL, ρL', a_pos, da, da', dρL, a_zero; B0_pos, nb; tau, v, v', dtau, dv; μc_pos | 22 | hG, hc, hH0, hΩΛ, X_nonneg, Lstar_pos, a0_pos, Fq_cont, Fq_zero; ρ, ρ_cont, ρ_nonneg, ρ_supp, dΦ, m_pos, m_lt_one, clock, clock_smooth; nested `Fld` 6, `SmF` 3 | 27 |

Totals: PRINCIPLE 12, RULE 1, MEASURED 10, CITED STEP 1, EXISTENCE / REGULARITY 49 (73 fields).
A7's `ClosedPremises`: PRINCIPLE 15, RULE 2, MEASURED 8, CITED STEP 2, EXISTENCE / REGULARITY 55 (82 fields).
No `EinsteinFRW` / `EinsteinFRWOn` field, no conservation field, no matter density other than nb.

Content carried by definitions (named, not hidden): rule 6 = A9's `Aof` (mu_K := 0) inside A15's `carrier`; A10's
`Lred`, `ELtau`, `nF`, `epsF`, `pF` (the reduced Lagrangian N a^3 f(tau'/N) and its jet partials); A11's held clock
`Qh`, `dens`; the record's `fq` (A10's and A11's are one function, `fq_same`); everything A7 and A15 list.

## Block 2: theorems that were premises in A7

- The background (`background F`, built: n := B0/a^3, n', dn and `matter_conserved` from A14 `dust_hasDeriv_at`,
  `dust_conserved_I`) and A13's background block on I (`background_holds`: dust dilution, H^2/H0^2, Friedmann,
  rho_L constant, a0 constant in time, the canonical a0, rho_crit = total density).
- Matter conservation: the dust content (above) and baryons plus the clock's full content with the stiff part kept
  (`ClockFRWHolds` (v), A14 `clock_conserved_full_I`).
- The clock on the background (`clock_frw_holds`): n_b = B0/a^3 = the background's matter density; charge
  a^3 n = X B0 on I (A14 `charge_const_I` + `share0`); the share n/n_b = X on I (constant because of the action, its
  value from the initial condition); continuity; eps = X B0/a^3 + K (X B0)^2/(2 mu_c^2 a^6), p = K (X B0)^2/(2 mu_c^2
  a^6); the exact content minus the dust content in `efe` is K (X B0)^2/(2 mu_c^2)/a^6 in density and in pressure.
- The static solution built from the density, M > 0, uniqueness, the cold term's absence given stiffness 0, the
  held-clock class (`static_all`: A15 `static_chain`, `sphere_holds`, `held_class_holds`).
- Schwarzschild-de Sitter from the cited reduced equations, horizons, photon sphere, r_M (`full_chain_bh`, A8).
- The Jeans relation at K = 4 pi G, mu = mu_c (`jeans_holds`: A12 `jeans_derived`, `rate_half_at_mu`,
  `jeans_locked`).

## Block 3: not derived, stays a premise

- The vacuum postulate (`vac`), equivalent to kappa = 1/2; 5.41 (`X_measured`, and the share's value enters only as
  the initial condition `share0`); L*; rule 5 (hypothesis of its conjunct) and rule 6 (A9's `Aof`, mu_K := 0).
- Einstein's equation (`efe`); baryon conservation (`baryons`); no slip (`noSlip`).
- The covariant reductions, CITED: (A) to the static Lagrangian (A5), to the minisuperspace Lagrangian
  N a^3 f(tau'/N) (A10), to the 1+1 weak-field Lagrangian (A6, used by A12); A8's reduced equations of the hole.
- A7's not-derived statements stay inside `ScopeHolds` (`ND_kappa_free`, `ND_X_Lstar_free`, ...).

## Block 4: the seam (U5, `seam_holds`)

The background's cold sector exists only with a positive stiffness mu_c (its charge X B0 > 0 needs f' != 0). The
static sector holds at stiffness 0, and at mu_c the held-clock density is non-zero somewhere in every shell of the
constructed sphere, so on a held clock the two cannot be one constant. Rule 6 is an input; this is the one-stiffness
problem, stated, not solved.

## Outside the implication

- The gate card (data comparison) is not in the Lean.
- 3-D existence (DRV1 S2b) and DRV1's five OPEN rows (S2b, S10c-disc, S12d, S13d, S14b) are unchanged.
- The falling / held join stays OPEN (A8, BHS1).
- Einstein's equation is taken with the clock's stiff remainder dropped (stated as a theorem, not hidden).
- A15's carrier is still an A7 `ClosedPremises` with a global background slot E0; the static conclusion does not
  read it (`static_indep` is `Iff.rfl`), and `StaticAll` / the seam quantify over every slot. The static sector and
  the interval background are not tied to each other beyond sharing G, H0, X, a0 (the sphere's density is not the
  background's).
- Witness numbers are placeholders: A15's static witness (FPC1's `T6_consistent` placeholder principles, rho = 1 sphere), A13's dust + Lambda
  background with Lambda density 1 and baryons m = 1, stiffness mu_c = 1, X = 5.41. It shows joint satisfiability,
  not a physical universe.

## Fixed paragraph

This is a closed implication chain, not a derivation of its premises. The vacuum postulate is equivalent to
kappa = 1/2. 5.41 and L* are measured. Rules 5 and 6 are inputs, and action (A) cannot produce rule 6's condition
(A5, A8, A15). kappa = 1/2, 5.41 and L* stay FITTED on the gate card. The gate card itself (data comparison) is
outside the Lean.

## Reproduction

`bash build_full.sh <temp dir>` (from anywhere): rebuilds FPC1, A1, A2, A5, A6, CLOSED, A9, A11, BHS1's three
committed modules, BHR1, A8 (BH), A15 (FS), A10, A14, A13, A12 and FPC1_FULL from source into the temp dir
(LEAN_NUM_THREADS=2, lean binary called directly, LEAN_PATH = temp dir + lake's path), writes
`fpc1_full_axioms.out`, `fpc1_full_premises.out`, and runs the twins into `fpc1_full_mutate.out`. No ChainCert, no
bare Mathlib import, `lakefile.toml` and every existing Lean file untouched.

## Addendum (2026-12-10, later): the time-dependent sector, lane DJN1

Append-only; nothing above is changed. The chain above is the static sector plus the homogeneous background. Lane
`closure_2026_12_10/DJN1_dynamic_join/` certifies the time-dependent 1+1 weak-field sector of the same action for any
smooth clock, in its own Lean files (`DJN1.lean`, `DJN1_A1.lean`; they import this lane's `FPC1_A6` only). They are
not part of `full_chain` and add no premise to it.

- The seam (Block 4) is a static statement. Its form for any motion is `DJN1.lock`, `DJN1.law_on_forces_gradient` and
  `DJN1.no_third_option_any_motion`: the law is on at an event only where the cold density has a gradient there, and
  a region with no cold density has no law, with no falling-or-held hypothesis (A8's disjunction is not needed).
- Also there: the continuity equation for the clock charge N = rho + P_x and its balance on a rectangle, the energy
  law H_t + F_x = Phi d_t rho_b (no outlet), the clock's equation of motion at the join, a supply bound, and the
  statement that a stiffness depending on the clock's own time is a time-only switch on a held zone.
- Reading: a time-dependent join of a falling and a held clock does not supply rule 6's condition either
  (`JOIN_VERDICT.md` in that lane). Rule 6 stays an input; Block 3 is unchanged.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED.
