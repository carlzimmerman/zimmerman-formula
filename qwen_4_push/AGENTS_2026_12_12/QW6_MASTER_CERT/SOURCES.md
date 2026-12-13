# QW6_MASTER_CERT — SOURCES

Everything below is read-only for this lane. No component source was edited; the anchors capture
(`qw6mc_anchors.out`) records SHA-256 before = after for all 149 sources in the import closure.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## 1. The order and the component lanes

| component | module(s) in the conjunction | source | own audit capture |
|---|---|---|---|
| QW5_S2B_MULTID | `QWMD_*.lean` (13 modules) → `QW5.S2bMulti.existsUniqueMin_of_bounded` | `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/` | `qwmd_axioms.out` (150 thms, 0 non-standard) |
| QW5_S2B_BUILD | `QW5S2B_*.lean` → `QW5.S2bBuild.poincareTest_iff_poincareCC` | `…/QW5_S2B_BUILD/` | `qw5_s2b_axioms.out` (80 thms) |
| QW5_S2B_CLOSE | `QW5C_*.lean` → `QW5.S2bClose.{wlsc,poincareTest,strictConvexQ,midpointGap}` | `…/QW5_S2B_CLOSE/` | `qw5_s2b_close_axioms.out` (41 + 83) |
| QW5_WSEQ | `QW5W_*.lean` → `QW5.Wseq.{existsUniqueMin,weakSeqCompact}` | `…/QW5_WSEQ/` | `qw5wseq_axioms.out` (25 + 35) |
| Form B | `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` → `Spine4.S2b.{formB_flux_lower,formB_bregman_lower}` | record | `FINAL_CHECK_2026_12_12.md` (probed) |
| QW5_B7_LAMBDA | `QW5B7_Lambda.lean` → `QW5B7L.{exists_two_roots,no_unit_rate_clock}` | `…/QW5_B7_LAMBDA/` | `qw5b7_axioms.out` (82 thms) |
| QW5_SHORTTIME | `QW5ShortTime*.lean` → `QW5ShortTime.shortTimeCoupledSolution_of_methodOfLines` | `…/QW5_SHORTTIME/` | `qw5st_axioms.out` (41 + 23) |
| QW5_CHAIN5 | `QW5Chain5*.lean` → `QW5Chain5.{localMovingContinuation_of_coupledSolution,exists_moving_continuation,certificate_on_continuation}` | `…/QW5_CHAIN5/` | `qw5c5_axioms.out` (42 + 3 + 5) |
| QW5_MOVING_BRIDGE | `QW5_Premises.lean`, `astra_63_push/Bridge.lean`, `astra_63_push/Unheld.lean` → `Astra63.Bridge.frozen`, `Astra63.Unheld.snapshot` | `…/QW5_MOVING_BRIDGE/`, `astra_63_push/` | `qw5_bridge_axioms.out` (3) |
| QW5_CERT_MOTION | `QW5CertMotion.lean` → `QW5CertMotion.{surface_law_static,z_inequality_flux}` | `…/QW5_CERT_MOTION/` | `qw5cm_axioms.out` (13) |
| QW5_HEALTH_SCREEN | `QW5HS_HealthScreen.lean` → `QW5HS.health_iff` | `…/QW5_HEALTH_SCREEN/` | `qw5hs_axioms.out` (53) |
| QW5_R5_SLIP | `QW5R5.lean` → `QW5R5.erad_closed` | `…/QW5_R5_SLIP/` | `qw5r5_axioms.out` (13) |
| QW5_S14B_TRACE | `S14bT_*.lean` (7 modules) → `QW5.S14bT.frozen_identity_imp_inner_term_zero` | `…/QW5_S14B_TRACE/` | `qw5_s14bt_axioms.out` (101) |
| QW5_ELV1_FINISH | `QW5EF_*.lean` → `QW5EF.T5_growth_bound_galaxy_discharged` | `…/QW5_ELV1_FINISH/` | `qw5ef_axioms.out` (30) |
| QW5_P_ELIM | `QW5_P_ELIM.lean` → `QW5PE.forceLaw_of_elP` | `…/QW5_P_ELIM/` | `qw5pe_axioms.out` (21) |

The component sources are read exactly as committed in their own lanes; `qw6mc_statements.out`
prints the type of each cited theorem as this run sees it.

## 2. The record sources reached by the closure

`fable_independent_2026/lean_2026/`: `SOB1/Pointwise`, `SOB1/Direct`, `SOB1/Diag`, `SOB1/Torus`,
`DRV1/*` (Law, Lattice, Field, Scale, Phantom, Lensing, Solar, Cosmo, Spine, Health, PPN, Disc,
Perturb, PNDerive, Scalar, G8bChain, Rules), `ELV1/*` (Variation3, FormB3, FRW, Bianchi,
Variation, Radial, Nulls3, Domain3, Wave4, Hardy3, Galaxy5, Energy4, Morawetz4, Slice5, Slice6,
IdentityG5, Smooth5, Integrate5, Window6, NoGo5, Witness6, Grow7), `BHS1/*` (Covariant,
Variations, Stationary, Stealth, Horizons, FarZone), `BHS1/H/Covariant`, `closure_2026_12_11`:
`HIL1_hilbert_variation/*`, `FPC1_first_principles_chain/*`, `SRA1_static_reduction_from_action/*`,
`TPS1_two_potential_static/*`, `SLP1_radial_slip/SLP1_Defs`, `FEQ1_field_equations/FEQ1_Defs`,
`GCW1_gravity_certificate_witness/{GCW1, gravcert_src/*}`, `SPINE4_lean_foundations/S14b/{EuclideanRay, PolarGap}`,
`closure_2026_12_10/BHR1_black_hole_relations/BHR1`,
`deepseek_push/AGENTS_2026_12_10/SPINE3/S14b_formdomain`,
`qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/{QW4EC_Form,QW4EC_Centr}`.

## 3. The named premises, and where their mathematical shape comes from

- **(N1) `hC1Slice : QW5ShortTime.MethodOfLines Qm Cm eta u1 u2`.** The printed hypothesis bundle of
  `QW5_SHORTTIME` (`REPORT.md` "exact hypotheses", `QW5ShortTimePicard.lean`). That lane reduced
  `ShortTimeCoupledSolution` to the bundle and left the bundle's construction (the C1 slice space,
  the method-of-lines field and its bounds) open. This lane consumes it exactly there.
- **(N2) `SymmetriserExists`.** Shape from `QW5_J_FORM/scripts/QW5_J_Form.lean`: L2
  (`QW5JF.no_definite_symmetriser_functional`) proves no symmetriser can be definite on the full
  4×4 kinetic symbol; L3 (`QW5JF.Hred_mul_Gred`, `QW5JF.Hred_posDef`) constructs the exact
  symmetriser on the constraint-reduced 2×2 symbol from the two nonzero magnitudes
  `k1 = 2a + e η²/(H_l Q0²)` and `k2 = σ_E/(8K)`. The pending step is the reduction from the
  member's own symbol to that 2-block; it is carried as a premise, not imported (QW5_J_FORM is not
  in the lane's frozen component list).
- **(N3) `StationaryMember Qm Cm eta u1 u2`.** Shape from `QW5_CARRIER_STATIONARY/QW5CarrierStationary.lean`
  (`residual_zero`, `flux_identity`, `euler_iff_flux`), stated in this module as the τ-independent
  form of `QW5Chain5.MovingFields` on the slab (carrier equation, cap, static force balance).
  Also not in the frozen component list; carried as a premise.
- **(F) `Lam kappa share`.** `MASTER_CARD_2026_12_12.md` Column B: Λ is an INPUT, κ = 1/2 is FITTED
  (k01–k04 prove the present action class does not fix it), the share 5.41 is FITTED
  (`QW5_FORMATION_NORM`: the normalisation is transport and selects no amount). No derivation of
  any of them exists in the record; this lane does not invent one.

## 4. The frozen reading

- `qwen_4_push/neon_suggestions/04_TWENTY_LANES_FOR_QWEN4.md` lane 20, part 1.
- `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` §4 (the certified index) and §11
  (the 12/17 ceiling; cited, not used).
- `qwen_4_push/AGENTS_2026_12_12/MASTER_CARD_2026_12_12.md` Column A (the certified rows) and
  Column B (postulated/fitted).
- `qwen_4_push/AGENTS_2026_12_12/FINAL_CHECK_2026_12_12.md` (S2B 150 + B7 82 + FormB probed at
  the standard axiom set).

## 5. Toolchain

Lean `4.34.0-rc2` (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`), Mathlib
`85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json` of
`fable_independent_2026/lean_2026`). One Lean process at a time; `LEAN_PATH` = the lane's single
outside-repo output folder plus the lake environment's package paths, with
`fable_independent_2026/lean_2026/.lake/build` removed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
