# VMX1 result — the a0 effect reads as a medium, and no branch gives a no-go on local, unitary, causal UV completions

> **Corrected 26 December 2026.** "The a0 effect reads as a medium" says too much. The data word rests on one item, E2, the trend of DESI groups with quiescence, and uncounted gas or a dark halo tied to quiescence would give the same trend (the caveat under Part D says half of this). Since then a0 was found to follow neither the local density of matter, nor the local expansion rate, nor the depth of the well a galaxy sits in (`closure_2026_12_24/SUR1_what_a0_follows/RESULT.md`; density and expansion averaged over 4 Mpc/h, while over 16 Mpc/h neither is settled).
> The flagship paper withdraws the statement in its version 1.23. The other half of this page, that no no-go follows, does not hang on it: `VMX1-NO-NOGO` holds from theory alone.

Lane `closure_2026_12_19/VMX1_vacuum_vs_medium`. Charter `FROZEN_CRITERIA.md` committed alone
first (local `8f71de72a7`). Information only; adopts nothing; **no gate word moves; frozen v3s
κ = 1/2 FITTED; footings never pooled; no existing/tracked file edited.** Record files read at
`fec044c743`.

## Verdict

**Lane word: `VMX1-MEDIUM`** (data word DATA-MEDIUM, from one item, E2).
**Theory alone, whatever the data: `VMX1-NO-NOGO`.**

The charter does not say which word leads when the data give MEDIUM and the theory gives
NO-NOGO. Both are reported. They agree on the point that matters: **no no-go on any class of UV
completion, string theory included, follows from the law or the data on record.** Lean
`medium_blocks_nogo` and `vmx1_theory_alone` certify that each of the two alone already
forbids a no-go word.

Script `vmx1_vacuum_medium.py`: normal **20/20**, exit 0. MUTATE (`VMX1_MUTATE=1`, analytic
F ∝ Y + Y² and every item forced CONSTANT): 17/20, the three bite lines fail, exit 1.
Lean `VacuumMedium.lean`: **11 theorems**, `lake env lean` exit 0, no `sorryAx`, axioms
`propext`/`Classical.choice`/`Quot.sound` only. `VacuumMedium_MUTATE.lean`: 3 elaboration
errors, exit 1.

## Part D — data classes (quoted from each lane at `fec044c743`)

| item | axis | class | why |
|---|---|---|---|
| E1 | SPARC galaxy-to-galaxy, SB, gas fraction | UNSETTLED | σ_int 0.176 dex, β +0.120 ± 0.035: ~100× TSC1's TVP prediction (≤ 1.8e-3 dex), so not CONSTANT. R1: the gas-dominated slope (+0.17 to +0.28, z ≈ 2.1) survives M/L and type controls, but kinematic systematics are untested. |
| E2 | DESI groups, quiescence | **VARIES** | DGA1: **SURVIVES-AUDIT / SURVIVES-AUDIT**. Own-code reproduction z +25.5; volume limit, redshift quartiles, mocks, permutation pass. Size 0.025–0.058 (stacked post hoc, still z +11). Measured hot gas leaves it +0.20 dex short. |
| E3 | ultra-diffuse galaxies | UNSETTLED | ZUD1 NO VERDICT |
| E4 | isolated-lens profiles | UNSETTLED | LSI1 NOT EVALUABLE, LIP1 SPLIT. SNL1's SCALES DIFFER is a lens-population difference, not an environment axis: noted, not counted. |
| E5 | wide binaries | UNSETTLED | WB3D1 NOT SEPARATED / FRAGILE / UNDER-POWERED on both footings |
| E6 | redshift | UNSETTLED | A0ZB5 UNPOWERED on both footings |

No item is CONSTANT. So the vacuum branch has **no** data support even before E2 is counted.
Caveat on E2: the group residual may be a baryon-census gap correlated with quiescence rather
than a change of the deep-MOND scale itself. The charter counts either as branch M, because
neither is the law holding exactly everywhere.

## Part T

- **T1, the flat limit (Lean `a0_tendsto_zero`, `deep_radius_unbounded`).** a0 = κc√(Gρ_DE) → 0
  as ρ_DE → 0⁺. The deep-regime radius of a 10¹¹ M_⊙ galaxy grows as ρ^{-1/4}: 12.2 → 386 kpc
  (canonical), 11.1 → 351 kpc (alt) as ρ_DE falls by 10⁶. In the flat vacuum, where positivity
  and causality bounds on the S-matrix are defined, the law **is** GR. No flat-space bound can
  reach it.
- **T2(a), non-analyticity (Lean `F2_unbounded`).** The deep-MOND kinetic term F ∝ Y^{3/2} has
  F'' = (3/4)Y^{-1/2}, unbounded as Y → 0. It is not a Wilsonian term around the vacuum. That
  excludes no UV theory. It says the effect must arise in the IR, from a background, a medium
  or massless loops, and not as a vacuum operator.
- **T2(b), propagation speed (Lean `deep_speed_sq`, `simple_mu_superluminal`).** Around a static
  gradient, c∥² = 1 + d ln μ / d ln x. This is **2 in the deep regime** and 1 + 1/(1+x) > 1 for
  the simple μ, so every AQUAL-type Lorentz-invariant scalar realisation is superluminal along
  the field. **This is the closest thing to a no-go the lane found, and it is not one.**
  Low-energy superluminality around a background is not forbidden for causal UV completions:
  QED in curved spacetime has superluminal low-energy photons (Drummond & Hathrell, PRD 22
  (1980) 343) and is causal (Hollowood & Shore, NPB 795 (2008) 138). See also Babichev,
  Mukhanov & Vikman, JHEP 02 (2008) 101. At most it disfavours the *minimal Lorentz-invariant
  scalar realisation* under the Adams et al. (2006) criterion, which is itself contested.
- **T2(c), de Sitter bounds.** AMP1 (uncommitted at read time, sha256 in `vmx1_results.json`):
  spectral positivity, leaf/island bounds and Higuchi are all inequalities. None is an
  exclusion the law breaks.
- **T3, medium existence (Lean `medium_reaches_any_a0`).** The Berezhiani–Khoury superfluid
  (PRD 92 (2015) 103510) has an analytic, unitary UV Lagrangian, phonons with P ∝ X^{3/2}
  (2XP''/P' = 1, the AQUAL deep limit), and a0 = α³Λ²/M_P. For any α > 0 it reaches any a0,
  including κc√(Gρ_DE), with Λ = √(M_P a0/α³). Existence holds. Nothing on the record is a
  branch-V observable a medium could not mimic: no item is CONSTANT, and the cluster shortfall
  is what a superfluid that breaks down in clusters predicts.
- **T4.** WGC1 (`WGC-FL-NOT-SELECTING-KAPPA`), TCC1 (`BOUNDS-NOT-SELECTING-KAPPA`, uncommitted
  at read time), K640 (dS swampland: a bound, no a0) and AMP1 (`AMP1-AMPLITUDE-NO-GO` on κ):
  each is a bound or a non-selection, never an exclusion of the law. Swampland conjectures do
  not count as exclusions in any case.

## What can and cannot be said about string theory

Nothing in the law, the data on record or the de Sitter bounds excludes string theory, or any
other local, unitary, causal UV completion. The reason is structural, and certified in Lean as
far as the mathematics goes:

1. The law disappears in the flat vacuum (T1).
2. Its deep-MOND structure is non-analytic, so it must come from the IR, not from the vacuum (T2a).
3. A healthy medium realises it with a free scale that can be set to the law's value (T3).
4. The data already lean toward a medium (E2).

`nogo_needs_all_three` shows what a no-go would need: vacuum data, a de Sitter-valid exclusion
and an observable no medium can mimic. Here all three premises are false. A Lean file that
"certified" a string no-go would have to postulate one of them as an axiom, and that is not a
result.

What VMX1 **does** support is a positive statement worth keeping. Any UV completion,
string theory included, must produce the law as a **medium or background effect** tied to the
dark-energy state, not as a vacuum operator. In a Lorentz-invariant scalar form it would
propagate superluminally along the field (c∥² = 2 in the deep regime). Of the minimal
realisations, the superfluid-medium class is the one that fits the record's environment
dependence.

## Files

`FROZEN_CRITERIA.md`, `vmx1_vacuum_medium.py`, `vmx1_vacuum_medium.out`,
`vmx1_vacuum_medium_MUTATE.out`, `vmx1_results.json`, `vmx1_results_MUTATE.json`,
`VacuumMedium.lean`, `VacuumMedium_build.out`, `VacuumMedium_axioms.out`,
`VacuumMedium_MUTATE.lean`, `VacuumMedium_MUTATE_build.out`, `VMX1_RESULT.md`.
