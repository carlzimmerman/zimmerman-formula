# SOURCES — QW4_GAMMA_LIMIT

Every record file read for this lane, with the commit pin of its last change at read time (2026-12-11/12).
"pin" is `git log -1 --format=%h -- <path>`; a path with no pin was untracked in the working tree.

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Wave and closure plan

| file | pin | read for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | the shared wave brief (work rules, deliverables, words) |
| `astra_63_push/CLOSURE.md` | 6d19b7f2a9 | §3 completeness: "Complete the lattice limit and Boltzmann step" |

## DRV1 derivation spine (the row S10c-disc)

| file | pin | read for |
|---|---|---|
| `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` | d1ed594f3e | the row's table entry, its PROVED-DISCRETE word, its named residual for COMPLETE, the CLOSED-margin list, §(d) A8-type lattices, the S10c-disc residual statements |
| `closure_2026_12_10/DRV1_derivation_spine/RESULT.md` | d1ed594f3e | the addendum narrative (A8 / A10) |
| `closure_2026_12_10/DRV1_derivation_spine/FROZEN_CRITERIA_A8.md` | 624a341192 | A8's frozen functional, targets L1-L5, the residual list (H^1, Poincare, weak lsc, Rellich, lattice-to-continuum), the MUTATE plan |
| `closure_2026_12_10/DRV1_derivation_spine/FROZEN_CRITERIA_A10.md` | 2977c6d16a | A10's frozen face lattice: g_f = (n_f, t_f), weights w_f = (1/2) A_f d_f, its reading as A8's `latE fB` with d = 2, the residual for COMPLETE |
| `closure_2026_12_10/DRV1_derivation_spine/drv1_a8_regress.py` | fd810cfe19 | A8's R1/R2 regression energy (`energy(u)`, `faces(u)`), which is the NORMAL-ONLY face lattice (T9's family F-N) |
| `closure_2026_12_10/DRV1_derivation_spine/drv1_a8_regress.out` | fd810cfe19 | the R1/R2 readings (the energy's critical point) |
| `closure_2026_12_10/DRV1_derivation_spine/DEPARTURES.md` | d1ed594f3e | DRV1's own departures (context for A8/A10's words) |

## SOB1 (the named continuum target and the T11 non-attempt)

| file | pin | read for |
|---|---|---|
| `closure_2026_12_10/SOB1_sobolev_box/FROZEN_CRITERIA.md` | 58408d4f18 | T7-T11, the object `Saq`, the data class (g, rho in L^2), T11 the Galerkin stretch goal |
| `closure_2026_12_10/SOB1_sobolev_box/RESULT.md` | dc0b131080 | T11 "not attempted"; the box continuum AQUAL result |
| `closure_2026_12_10/SOB1_sobolev_box/DEPARTURES.md` | dc0b131080 | D4: "The Galerkin-to-continuum stretch goal was not attempted" |
| `fable_independent_2026/lean_2026/SOB1/Functional.lean` | dc0b131080 | `Saq`, `aqual_exists`, `aqual_unique`, `aqual_existsUnique`, `aqual_weak_EL` (the Gamma-limit target) |
| `fable_independent_2026/lean_2026/SOB1/Lattice.lean` | (untracked, sha256 6d4a1b88…4dd13d) | checked only; it is the lattice-sum lemma, not a lattice discretisation; no use made of it |

## HLZ1 (the production face field)

| file | pin | read for |
|---|---|---|
| `closure_2026_12_10/HLZ1_helmholtz_curl_term/hlz1_core.py` | df85f80070 | `Grid.cell_grad` (lines 70-82) and `Grid.face_fields` (lines 84-119): the normal difference, the linear transverse interpolation with weights (1-wl, wl), the `no_transverse` flag |

## Lean record modules imported (read for statements, never edited)

| file | pin | read for |
|---|---|---|
| `fable_independent_2026/lean_2026/DRV1/Lattice.lean` | fd810cfe19 | A8: `fB`, `latE`, `Poinc`, `fB_*`, `poinc_bound`, `latE_coercive`, `latE_exists`, `latE_unique`, `formB_lattice_existsUnique`, `formB_lattice_EL`, and the residual list naming "a mesh-uniform Poincare constant" |
| `fable_independent_2026/lean_2026/DRV1/Law.lean` | c667ea6122 | `DRV1.F`, `DRV1.muB`, `F_hasDeriv`, `muB_eq_Fprime`, `flux_from_F` |
| `fable_independent_2026/lean_2026/DRV1/Variational.lean` | e10557be76 | A10: `poinc_of_comp`, `variational_lattice_existsUnique` |
| `fable_independent_2026/lean_2026/ELV1/FormB3.lean` | e4716ef59b | `Fabs`, `FdB`, `LB`, `flux_eq`, `formB_stationary3_iff` (the continuum functional and its EL) |

## Record scripts and outputs re-used as data (read only)

| file | pin | read for |
|---|---|---|
| `closure_2026_12_10/DRV1_derivation_spine/drv1_a8_regress.py` | fd810cfe19 | the exact face list / weights of F-N, re-implemented on a uniform grid in `qw4gl_face.py` |
| `closure_2026_12_10/DRV1_derivation_spine/drv1_a8_regress.out` | fd810cfe19 | R1/R2's reported residuals (context only; no number of this lane's comes from it) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S14B_DOMAIN/REPORT.md` | 4ec1d2c6d2 | the report and results-JSON conventions of this wave (format only) |
| `fable_independent_2026/lean_2026/SOB1/Box.lean` | dc0b131080 | `B.W`, `B.lam`, `B.phi`, `B.gradL` (the sine-series representation behind SOB1's `Saq`) |

## Numerical libraries

Python 3.13.9, numpy 1.26.4, scipy 1.14.1 (local installation, no network). Lean 4.34.0-rc2,
Mathlib 85e3a25e006c35636f0e53b0e9296caca2685bc0 (`lake-manifest.json`).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
