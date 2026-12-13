# QW4_ELV1_CENTER — SOURCES (every record file read, with commit pin)

Lane QW4_ELV1_CENTER, wave 2026-12-11. Read-only outside this folder; nothing outside was modified.
Pins are `git log -1 --format=%h -- <path>` at the time of the run (branch main, shared). Carl's
decision (2026-12-11). Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and
L* FITTED; footings never pooled.

## Criteria and the question

| file | pin | what was taken from it |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | shared brief (present in the worktree) | the wave's house style, commit discipline, deliverable list, doors closed |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/FROZEN_CRITERIA.md` | 3b39241092 | the frozen statements C-a..C-e, M-a..M-c, W1, thresholds, twins, words (see DEPARTURES QD4) |
| `closure_2026_12_10/ELV1_variation_and_bianchi/RESULT_A6.md` | 086f34dcf3 | the four A6 open items; the galaxy energy-conservation statement; the local-energy-decay obstruction |
| `closure_2026_12_10/ELV1_variation_and_bianchi/FROZEN_CRITERIA_A6.md` | (read for the A6 wording) | A6's frozen question and departures D33 |
| `closure_2026_12_10/ELV1_variation_and_bianchi/DEPARTURES.md` | (read for D33) | D33: `growth_bound_galaxy` carries `hcons` |
| `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` | (read as the build pattern) | the build-from-source pattern copied and adapted at REPO depth three levels |

## Lean record modules in the import closure (all under `fable_independent_2026/lean_2026/`)

| module | pin | what was used |
|---|---|---|
| `ELV1/Galaxy5.lean` | 79be5250c6 | `galG`, `vGal`, `gGal`, `wGal`, `galG_quad`, `galG_lower`, `galG_upper`, `continuous_galG`, `galG_nonneg`-family, `norm_vGal`, `fderiv_norm_apply`, `formB_DJ_lower/upper`, `wGal_core` |
| `ELV1/Nulls3.lean` | 00b834c7ab | `Jv`, `Jv_hasFDerivAt`, `Jv_hasFDerivAt_zero`, `Jv_contDiff`, `fderiv_Jv_norm_le`, `Eu` |
| `ELV1/Hardy3.lean` | bfc559f1e2 | `sq3`, `sq3_nonneg`, `continuous_sq3` |
| `ELV1/Energy4.lean` | bfc559f1e2 | `emb`, `embL`, `pdi_slice`, `hasDerivAt_time`, `continuous_emb2`, `energy`, `energy_conserved`, `integral_pdi_zero` |
| `ELV1/Wave4.lean` | bfc559f1e2 | `pdi` calculus (`pdi_add/sub/mul/pow2/const_mul/const/sum/coord/eventuallyEq/symm`), `differentiableAt_pdi`, `eDen`, `gflux`, `ecur`, `energy_identity`, `local_conservation`, `mult`, `sgrad2`, `mcur`, `mden`, `sdiv`, `slap`, `bulk` |
| `ELV1/Morawetz4.lean` | bfc559f1e2 | `rsq`, `rad`, `aN`, `bN`, `aE`-family API, `pdi_aN`, `sdiv_aN`, `slap_bN`, `morawetz_neon_bulk` context, `pdi_comp` (Fin 4) |
| `ELV1/Slice5.lean` | (in closure via Slice6) | `SuppK`, `tail_emb`, `continuous_slice`, `hasDerivAt_sliceInt` |
| `ELV1/Slice6.lean` | 04cca06cfe | `SuppKI`, `SuppKI.emb`, `SuppKI.pdi`, `integrable_sliceI`, `hasDerivAt_sliceIntI`, `sliceInt_pdi_succI`, `energy_conservedW` (the C^1-medium window theorem whose pattern C-d generalises) |
| `ELV1/Smooth5.lean` | 79be5250c6 | `sE`, `aE`, `bE`, `contDiff_sE`, `bulk_closed`, the smoothing pattern |
| `ELV1/Integrate5.lean` | 79be5250c6 | `sq3_pos`, `ae_ne_zero3`, `rsq_emb`, the integration-step pattern |
| `ELV1/IdentityG5.lean` | 79be5250c6 | `qform`, `mcurG`, `bulkG`, `morawetz_identity_G` (instantiated as T6) |
| `ELV1/Grow7.lean` | 086f34dcf3 | `l2s`, `growth_bound`, `growth_bound_wave`, `growth_bound_galaxy` (the theorem whose `hcons` C-d must supply) |
| `ELV1/Domain3.lean`, `ELV1/Variation3.lean`, `ELV1/FormB3.lean`, `ELV1/Window6.lean`, `ELV1/NoGo5.lean`, `ELV1/Witness6.lean`, `DRV1/Law.lean` | (closure) | context only: `IsTestU`, `integrable_of_zero_off`, `pdi_zero_on`, `pdi_summation`, `window`/`witness` API, `muB` |

## Mathlib (through the record's lake manifest)

`Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts` (`integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable`, whose hypotheses only ask differentiability on the other factor's support — the key that makes the excision possible), `Mathlib.Analysis.SpecialFunctions.SmoothTransition` (`Real.smoothTransition`: `zero_of_nonpos`, `one_of_one_le`, `contDiff`, `nonneg`, `le_one`), `Mathlib.MeasureTheory.Measure.Lebesgue.Basic` (`volume_pi_pi`, `Real.volume_closedBall`), `Mathlib.MeasureTheory.Integral.Bochner.Set` (`integral_indicator_one`, `setIntegral_const`).

No network was used; all numbers come from the lane's own rerunnable scripts and the captured `.out`
files listed in REPORT.md.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
