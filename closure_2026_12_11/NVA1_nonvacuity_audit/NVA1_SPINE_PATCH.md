# NVA1 patch for DRV1's spine (for DRV1 to apply; not applied by NVA1)

Origin: NVA1 (criteria 0c75584bd9; result: see VERDICT.md). Carl's decision (2026-12-11). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

NVA1 changes no count and no word. It reports Lean-proved facts about hypothesis classes that four rows rest on.
Grading is DRV1's.

## Row S14b (OPEN): do not apply ELV1_SPINE_PATCH_5's "integrated decay PROVED" as written

`ELV1.D3.MorawetzIntegration` quantifies over C^2 solutions whose spatial support lies in one compact set at every
time t. `NVA1.C.degenerate_MorawetzIntegration_class`: for A, B > 0 that class holds only psi = 0. So
`ELV1.D3.morawetzIntegration_proved` (ELV1 A4) is a valid proof of a statement about the zero wave, and the bound it
states holds with every constant, C = -1 included (`NVA1.C.degenerate_MorawetzIntegration_negC`).

Proposed residual text for S14b:
> integrated local energy decay on R^3 stays OPEN: the Prop `MorawetzIntegration` as written is degenerate (its
> support condition is uniform in time; NVA1). To be restated with the compact set depending on T (support for t in
> [0, T]) or for finite-energy data, and A4's proof re-run on that class.

ELV1 A4's other results (weighted Hardy on open sets with a field, the R^3 no-go, the pointwise identity M1G) were
witnessed or are no-gos by design and are not affected.

## Row S12d: `coeff2_zero`

`NVA1.B.degenerate_coeff2_zero`: the hypothesis of `DRV1.coeff2_zero` forces C2 = C3 = C4 = 0;
`NVA1.B.degenerate_coeff2_zero_on_ansatz`: the row's ansatz never meets it. The row's theorems `beta_from_action` and
`beta_one` do not use the lemma. Proposal: drop `coeff2_zero` from the row's cited list, or restate it with the
hypothesis "= o(e^2)".

## Rows S1, S13a, S13c: `Background`

`DRV1.Background` asks a(t) > 0 at every real t. `NVA1.A2.empty_bg_matter_lambda` and
`NVA1.B.empty_background_with_matter_and_nonneg_lambda`: no member has baryons (n(0) > 0, 1 + X > 0) with
rho_L >= 0. Members exist (de Sitter with n = 0; a static one with rho_L < 0), so `Background.dust` and
`Background.expansion` are not empty, but they say nothing about an expanding universe with baryons and
non-negative rho_L. DEPARTURES D7 says this in prose; FPC1 A13 proved it for its own structure
(`FPC1A13.no_global_matter_nonnegLambda`) and has the background on an interval with a matter witness. Proposal: point S13a and S13c at the interval statements (FPC1 A13), keep `Cosmo.friedmann_share`
and `Cosmo.conserved_comoving` (pointwise, unaffected), and note under S1 that the consistency witness has no
matter.

## Row S18 and DRV1 A20's axiom list: `BHS1H.A7.VarOK`

`NVA1.D.varOKH_trivial`: the class in `BHS1/H/Stationary.lean` is the zero variation, as BHS1 A7's was
(`HIL1.varOK_trivial`). Its 22 theorems and `BHS1H.A9.stationary_on_wide_domain` are statements about the zero
variation. HIL1 repaired the chart between the horizons (`HIL1.total_action_stationary`); the wide domain has no
repaired integrated statement yet. DRV1 A20's axiom file prints `BHS1H.A7.stealth_action_stationary`. The pointwise
Euler-Lagrange identities on the wide domain do not use the class.

## For every Lean lane (proposal for the checklist's header)

Standard axioms, no `sorry` and failing mutation twins do not detect an empty or trivial hypothesis class. Proposed
standing check: every class a headline theorem quantifies over gets a Lean witness with a non-trivial element, and
where the conclusion is an estimate, a theorem that it fails for some constant on some element (so the estimate is
not vacuous).
