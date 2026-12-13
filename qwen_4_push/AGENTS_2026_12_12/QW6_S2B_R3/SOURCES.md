# QW6_S2B_R3 — SOURCES (every record file read, with commit pin)

Repo: `zimmerman-formula`, branch `main`, PUBLIC. Lane folder:
`qwen_4_push/AGENTS_2026_12_12/QW6_S2B_R3/`. Everything outside that folder is read-only; nothing
here was edited, and no record file was rewritten. Lane folder files written by this lane:
`FROZEN_CRITERIA.md` (committed alone first, `b71ded41a3`), `QW6R3_EL.lean`, `QW6R3_Bound.lean`,
`QW6R3_Limit.lean`, `QW6R3_Unique.lean`, `build_qw6.py`, `twins/`, `twins/controls/`, this file,
`REPORT.md`, `DEPARTURES.md`, `QW6_S2B_R3_results.json`, and the generated captures
`qw6r3_build.out`, `qw6r3_axioms.out`, `qw6r3_twins.out`, `qw6r3_anchors.out`. `_scratch/` is
untracked and not committed.

## Wave briefs and dispatch

| file | commit pin | what it fixed here |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, commit discipline, lane words, Lean requirements (standard axioms, zero sorry, build from source outside the repo, peak RSS, witnesses, termination line) |
| `qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md` §E2 | `a0747f88ae` | the frozen task: EL link, uniform bound on `B_R`, weak-compact limit + Minty, uniqueness in the decay class |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` | `655f5dc9c2` | the state of the record at freeze (S2b bounded domains closed; unbounded not claimed; A6/A7/A8/A9 status) |

## Read-only Lean lanes (the machinery ported or cited here)

| file | commit pin | what it supplies |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/QWMD_*.lean` (13 modules) | `31250028f0` | the admissible space `QW5.S2bMulti.H Omega` (graph-norm completion of `C_c^inf(Omega)`), `Qfun`, `Jfun`, `subgradFun`, `Qfun_subgrad`, `DfLp`/`DfLp_coeFn`, `grad_sub_coeFn`, `existsUniqueMin_of_bounded`, `existsUniqueMin_ball`, `exists_poincareTest_of_bounded`, `weakSeqCompact`, the Hilbert engine `exists_pairing_tendsto_subseq`, `separableSpace_lp_vec`, `lp_norm_sq`. 150 theorems, standard axioms. |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` | **untracked in the record** (`git status` `??`); SHA-256 in `qw6r3_anchors.out` | `SOB1.Coef`, `SOB1.Coef.Pf`, `SOB1.Coef.Df`, `Pf_subgrad`, `formB_flux_lower`, `formB_bregman_lower`, `formB_bregman_two_sided` |
| `fable_independent_2026/lean_2026/SOB1/Pointwise.lean` | tracked at `dc0b131080` | `SOB1.Coef.Df_bound`, `Df_continuous`, `Pf_continuous` |
| `fable_independent_2026/lean_2026/SOB1/Flux.lean` | **untracked in the record**; SHA-256 in `qw6r3_anchors.out` | `SOB1.Df_eq` (`Df = (2c/a0^2) • gB`), `formB_Df`, `formB_Df_coco` |
| `fable_independent_2026/lean_2026/SOB1/Renorm.lean` | **untracked**; SHA-256 in `qw6r3_anchors.out` | `SOB1.RN.formB_lower` (form B's coercivity, cubic small / quadratic large) |
| `fable_independent_2026/lean_2026/SOB1/Exhaust.lean` | **untracked**; SHA-256 in `qw6r3_anchors.out` | `SOB1.EX.minty_trick`, `shift_coco`, `shift_strict`, `shift_coercive`, `uniform_bound_radial` (the l = 0 Hardy model) |
| `fable_independent_2026/lean_2026/SOB1/Glue.lean` | **untracked**; SHA-256 in `qw6r3_anchors.out` | `SOB1.GL.wt`, `bound3_pointwise`, `bound3` (the 3-D uniform bound in flux form), `local_L2`, `flux_L2` |
| `fable_independent_2026/lean_2026/SOB1/Unique.lean` | **untracked**; SHA-256 in `qw6r3_anchors.out` | `SOB1.R3U.WeakSol`, `InClass`, `ExistsR3`, `unique_R3`, `formB_unique_R3`, `existsUnique_modulo`, `AB` |
| `fable_independent_2026/lean_2026/SOB1/{R3,Coco,Box,DQ,Diag,Direct,Trig,Space,Forms,Complete,H1c,H2loc,Functional,Lattice,Poisson,PoissonC2,Witness,Nir*}.lean` | **untracked** except as above | the import closure that `Unique`/`Glue`/`Exhaust` reach (compiled from source by `build_qw6.py`, anchors printed) |

## Record analytic input (read, not formalised here)

| file | pin | what it supplies |
|---|---|---|
| `closure_2026_12_10/SOB1_sobolev_box/RESULT_A6.md` | in `dc0b131080` | uniqueness on R^3 in the C^1 deep-MOND class (`InClass`), the `ExistsR3` residual |
| `closure_2026_12_10/SOB1_sobolev_box/RESULT_A7.md` | in `dc0b131080` | form B's actual growth (quadratic at high gradient; **never** the deep-MOND cube space), the l = 0 Hardy inequality `hardy_1d`, `renorm` flux |
| `closure_2026_12_10/SOB1_sobolev_box/RESULT_A8.md` | in `dc0b131080` | `minty_trick`, `shift_coco`, `uniform_bound_radial`, the l = 0 model |
| `closure_2026_12_10/SOB1_sobolev_box/RESULT_A9.md` | in `dc0b131080` | the box-exhaustion glue, the 3-D bound in flux form, `PoincareWirtinger`, `DeepMONDDecay` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/WEAK_EXISTENCE.md` | untracked | the record's statement of the weak-existence problem (read for terminology only) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/REPORT.md` | `31250028f0` | the bounded-domain result this lane exhausts from (d = 1,2,3; ball/cube/bounded measurable) |

## Pinned toolchain and library

| file | pin |
|---|---|
| `fable_independent_2026/lean_2026/lean-toolchain` | `leanprover/lean4:v4.34.0-rc2` |
| `fable_independent_2026/lean_2026/lake-manifest.json` | mathlib revision `85e3a25e006c35636f0e53b0e9296caca2685bc0` |

## Pinned Mathlib sources read (the only external facts this lane relies on)

| file | fact used |
|---|---|
| `Mathlib/Analysis/Calculus/ParametricIntegral.lean` | `hasDerivAt_integral_of_dominated_loc_of_deriv_le` — the Gateaux derivative of `Qfun` (E1) |
| `Mathlib/MeasureTheory/Function/LpSeminorm/Basic.lean` | `MemLp.of_le_mul`, `MemLp.ae_eq`, `MemLp.coeFn_toLp`, `integral_nonneg_of_ae` |
| `Mathlib/MeasureTheory/Function/LpSpace/Basic.lean` | `Lp.norm_le_norm_of_ae_le` (the flux Lipschitz bound) |
| `Mathlib/MeasureTheory/Integral/Bochner/Set.lean` | `setIntegral_mono_on_ae`, `setIntegral_le_integral` (the local bound) |
| `Mathlib/MeasureTheory/Integral/DivergenceTheorem.lean` | **read, not used**: the divergence-theorem route to the zero-flux identity `∫ grad φ = 0` that would remove the renormalisation; it needs a `Preorder` on the domain and the coordinate transfer, so it was not formalised (recorded so the next wave does not re-discover it) |
| `Mathlib/Topology/.../squeeze_zero_norm` | the hemicontinuity of the flux map |

## What this lane did not read

No measurement data, no `astra_63_push/**`, no other lane's folder outside the ones listed above.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
