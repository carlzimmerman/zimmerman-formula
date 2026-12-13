# DEPARTURES — QW4_S18_INTEGRATED

Deviations from `FROZEN_CRITERIA.md`, each with what changed and why. None changes a frozen claim's content
downwards; every departure is a name, an added A7-own hypothesis, or a helper.

- **D1 — target names.** Several frozen placeholders were given final names. Content unchanged:
  `UW_eq_pgRadii` → `pgRadii_eq_UW`; `dSitter_radius_not_in_pgRadii` → `degenerate_radius_not_in_pgRadii`
  and `degenerate_radius_not_in_pgChart`; `no_pg_clock_limit_at_bifurcation` is present under that exact name
  and also as `pg_clock_no_limit_at_bifurcation`; `bifurcation_excluded_from_pg_scope` present as frozen.
- **D2 — `W(0) = F(0) = 0` on the pointwise and matter statements.** `chart_identity_pg`,
  `matter_first_variation_zero_pg` and `sds_action_EL_pg_discharged` carry `hW0 : W 0 = 0` and
  `hF0 : F 0 = 0`. PGHorizon's `matter_action_EL_pg` (whose vanishing Euler-Lagrange operators the chart
  identity uses) is stated with them; A7's own `matter_first_variation_zero` also carries both. A7's
  `chart_identity` did not need them because it keeps the `ELg` term with its value `(1/2) Sg g_nm (W(0) +
  gam F(0))`; on the enlarged chart the same term is killed by the two A7 hypotheses. No frozen statement
  gained a hypothesis it did not already have in A7's callers.
- **D3 — the A7-`Phi` interchange is OPEN, not ported.** The lane proves the flux integration
  (`div_integral_zero_pg`), the chart identity (`chart_identity_pg`) and the matter first variation
  (`matter_first_variation_zero_pg`) on the enlarged chart, and proves differentiation under the integral there
  in FEQ1's vocabulary (`matter_hasDeriv_pg`). A7's own block (d) (`Phi_cont`, `lip_bound`, `action_hasDeriv`)
  is not ported; the named missing step is the density bridge `A7.Phi ↔ FEQ1.vj` plus `cont_Ldens` on the PG
  chart. This is the frozen outcome for T9's interchange clause (PROVED MODULO / OPEN named), not a change of
  target.
- **D4 — two private lemmas restated.** `pgRadius_ne'` and `shift_hasDeriv'` in `QW4S18_MatterPG.lean` are the
  bodies of PGHorizon's `private` lemmas `pgRadius_ne` and `shift_hasDeriv`. The record file is not edited; the
  bodies are copied because Lean's `private` hides them from importers. The public record lemmas used are
  `isOpen_pgRadii`, `pgRadii_of_nonpos_f`, `pgRadii_eq_positive`, `static_subset_pgRadii`, `shift_contDiffAt`,
  `det_inverse_neg_pg`, `sds_einstein_pg`, `matter_action_EL_pg`, `sds_action_EL_pg`.
- **D5 — twins' failure modes.** Twin 1 fails with a type mismatch (`ContDiff ℝ ∞` bump against the expected
  analytic `ContDiff ℝ ⊤` field) AND an unsolved goal (`closedBall ⊆ D6 (US)` is false away from the static
  chart); twin 2 fails with `unsolved goals` (the flux at a horizon point is not zero). Both failures are
  content failures in the twin file; both controls compile. A concrete control theorem
  (`control_flux_ne_zero_at_horizon`) proves the twin-2 pointwise claim false (value `4` at `r = 2`,
  `theta = pi/2`, `M = 1`, `Lam = 0`).
- **D6 — chart identification instead of redefinition.** The lane does not redefine `pgRadii` or `UW`; it proves
  `pgRadii M Lam = UW M Lam` and works with both sets. So the atlas statements are tied to the record's S18
  definition and to BHW1's chart by a theorem.
- **D7 — peak memory measurement.** `build_s18.py` runs each Lean process under `/usr/bin/time -l` and reports
  the maximum resident set size of the largest one; the number is in `qw4_s18_build.out` and in the results JSON.
- **D8 — no first kill fired.** No threshold exists in this lane (no numeric test), so there is no first-kill
  line; the twin/control table is the whole control report.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
