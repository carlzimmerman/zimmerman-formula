# QW4_S18_INTEGRATED — frozen criteria

Row S18 of the gravity spine (SPINE4 row table, `closure_2026_12_11/SPINE4_lean_foundations/README.md`).
Lane folder: `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/`. This file is committed alone, before any
script, Lean source, number or build output exists in the folder.

House rules inherited from `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`: no network; no fabricated numbers;
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled; a negative result is a deliverable.

## The frozen question

On the ENLARGED Painleve-Gullstrand (PG) chart of the Schwarzschild-de Sitter hole — the chart of
`closure_2026_12_11/SPINE4_lean_foundations/S18/PGHorizon.lean`, where the shift is real and smooth
(`r > 0` and `w = 1 - f > 0`, so the horizon `f = 0` and the interior `f < 0` are inside the chart):

1. Extend A7's compact-support flux integration and differentiation under the integral
   (`fable_independent_2026/lean_2026/BHS1/Stationary.lean`, blocks (c)-(d)) to this chart.
2. Derive the INTEGRATED gravitational first variation in Lean: `BHS1.A7.HilbertIntegrated` takes the
   gravitational first variation `dSgrav` as a supplied function; `S18/PGHorizon.lean`'s pointwise
   `sds_action_EL_pg` takes a distinct pointwise Hilbert premise. Close the gap: define the gravitational
   first variation from the action difference `HIL1.dS` (HIL1's Lean Einstein-Hilbert density, no cited
   formula) and PROVE, on the enlarged chart, that its derivative is the (4.66) integral
   `int sqrt(-g) (G_mn + Lam g_mn) dG^mn / (4K)` with the (4.61) divergence dropped under compact support.
3. State the atlas (static chart inside the PG chart), the axis and singular/de Sitter-radius exclusions, and
   the bifurcation exclusion with an admissible clock: BHS1 A10
   (`fable_independent_2026/lean_2026/BHS1/H/Bifurcation.lean`) proves the PG clock has NO finite limit at
   the bifurcation sphere, so PG-chart statements cover the black-hole branch only.

## Frozen statements and words

Targets, with the word each will carry in `REPORT.md`. The scope is the enlarged chart
`D6 (pgRadii M Lam)`; no statement below is claimed outside it.

| # | Target (Lean name, namespace QW4S18) | Word if compiled |
|---|---|---|
| T1 | `UW_eq_pgRadii`, `pgChart_eq_wide`, `staticChart_subset_pgChart`, `isOpen_pgChart`, `axis_not_in_pgChart`, `origin_not_in_pgChart`, `dSitter_radius_not_in_pgRadii`, `horizon_in_pgChart`, `interior_in_pgChart`, `pgChart_admissible_clock` (MBg with clock `Tc` on `D6 (pgRadii)`) | PROVED (atlas, scope `D6 (pgRadii M Lam)`) |
| T2 | `pg_background` (HIL1 `Background (D6 (pgRadii M Lam)) (giS s M Lam)`), `EinG_pg` | PROVED (chart background) |
| T3 | `gravity_first_variation_pg` (HasDerivAt form) and `hilbertIntegrated_pg_derived` (A7-form, `dSgrav := fun δ => deriv (fun eps => HIL1.dS Lam K (giS s M Lam) δ.G eps) 0`): the integrated gravitational first variation DERIVED, not supplied | PROVED (integrated first variation, enlarged chart, smooth compactly supported symmetric metric variations) |
| T4 | `hilbertIntegrated_A7_closed`: A7's `HilbertIntegrated s M Lam K dSgrav` holds for the derived `dSgrav`, plus `analytic_class_zero`: A7's `VarOK` class holds only the zero variation (the HIL1 `varOK_trivial` trap, restated at our chart) | PROVED (hypothesis closed) + PROVED (vacuity of the analytic class) |
| T5 | `gravity_first_variation_zero_pg` (`s^2 = 1`) | PROVED (stationary gravity part, scope) |
| T6 | `sds_action_EL_pg_discharged`: PGHorizon's pointwise action equations with the Hilbert premise instantiated by the Lean expression `Sg * Ein / (4K)` and discharged | PROVED (pointwise premise discharged, scope) |
| T7 | `div_integral_zero_pg`: A7's flux `J_b = -gam F'(0) sqrt(-g) g^{bc} dP_c` has `int d_b J_b = 0` on the enlarged chart for every smooth compactly supported `dP` supported in the chart | PROVED (flux integration extended) |
| T8 | `no_pg_clock_limit_at_bifurcation`, `pg_clock_tendsto_atBot`, `bifurcation_excluded_from_pg_scope`: A10's no-finite-limit result restated for the record's clock, and the scope statement that the integrated variation is a black-hole-branch statement | PROVED (exclusion, Lambda = 0, M > 0) |
| T9 | matter first variation `int Dfv = 0` and the interchange `d/d eps int Phi = int Dfv` in A7's vocabulary on the enlarged chart (full chart identity on the PG chart) | attempted; if not compiled: PROVED MODULO <named step> or OPEN (<named step>) |

Housekeeping targets, not physics: zero `sorry`/`admit`; standard axioms only
`[propext, Classical.choice, Quot.sound]`; `#print axioms` over every theorem in namespace `QW4S18`; build from
source into an empty folder outside the repository with the record build folder off the search path; peak
resident memory reported; the run ends with `QW4_S18_INTEGRATED BUILD OK` only if every compiled target holds.

## Controls, twins, failure rules

Twins (each must FAIL to compile, on content; a twin that compiles means these criteria are wrong and the fact
is recorded in `DEPARTURES.md`):

- **Twin 1 — zero-variation class admitted.** A file that states the integrated first variation at A7's
  analytic `VarOK` class as a statement with content (existence of a `VarOK` variation with a non-zero metric
  entry on the PG chart). It must fail: HIL1's `varOK_trivial` says every `VarOK` field is identically zero.
- **Twin 2 — boundary term kept at f = 0.** A file that keeps the (4.61) boundary term: it states the
  integrated formula for a variation class whose only support condition is vanishing on the old chart's
  boundary `f = 0`, with no compact support inside the enlarged chart. It must fail: the divergence term is a
  boundary term at the chart's outer edge and is not removed by a condition at `f = 0`.

Controls (each must compile): the same two statements with the mutation undone — (C1) a non-zero smooth-class
variation on the PG chart (a bump at the horizon point), (C2) the derived integrated formula with the true
compact-support class.

Failure rules:

- No numeric threshold is used by this lane; there are no fabricated numbers. The only counted quantities are
  compiled declarations, axiom lines and twin exit codes, each produced by a rerunnable script.
- If a target does not compile it is OPEN with its named remaining step, never silently dropped and never
  claimed. `PROVED MODULO <step>` is used only when every other ingredient of that target is compiled.
- The words `PROVED`, `PROVED MODULO`, `OPEN`, `REFUTED`, `NOT EVALUATED`, `STATEMENT FALSE` are used exactly
  as above; closure is claimed only for the scope established.

## Sources read before this freeze

`qwen_4_push/AGENTS_2026_12_11/BRIEF.md`; `closure_2026_12_11/SPINE4_lean_foundations/README.md`;
`closure_2026_12_11/SPINE4_lean_foundations/S18/PGHorizon.lean`;
`closure_2026_12_11/HIL1_hilbert_variation/{VERDICT.md,HIL1_Defs.lean,HIL1_SdS.lean}`;
`closure_2026_12_11/FEQ1_field_equations/{VERDICT.md,FEQ1_Defs.lean}`;
`closure_2026_12_11/BHW1_hole_wide_chart/{VERDICT.md,BHW1.lean}`;
`fable_independent_2026/lean_2026/BHS1/{Stationary.lean,Variations.lean}`, `BHS1/H/Bifurcation.lean`.
Full list with commit pin in `SOURCES.md`.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
