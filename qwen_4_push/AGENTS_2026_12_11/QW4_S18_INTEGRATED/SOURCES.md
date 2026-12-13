# SOURCES — QW4_S18_INTEGRATED

Every record file read for this lane, with the commit that last touched it and the pinned commit of the run.
Repo root: the shared worktree of `zimmerman-formula` on branch `main`. Lane HEAD at the criteria commit:
`adb488d709` (FROZEN_CRITERIA.md, committed alone). Record files below are read-only for this lane.

| file | last commit | note |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `1fbf00cdc6` | the shared wave brief |
| `closure_2026_12_11/SPINE4_lean_foundations/README.md` | untracked in the worktree | row S18 text and the residual list; SHA-256 recorded in `qw4_s18_anchors.out` when imported |
| `closure_2026_12_11/SPINE4_lean_foundations/S18/PGHorizon.lean` | untracked in the worktree | the enlarged-chart pointwise theorems; imported (`S18.PGHorizon`) |
| `closure_2026_12_11/HIL1_hilbert_variation/VERDICT.md` | `ca4a122ffc` | HIL1's word and its blocks H1/H2, S1-S5, V, C |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Defs.lean` | `ca4a122ffc` | `Field`, `Background`, `Variation`, `dS`, `LEH` |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Main.lean` | `ca4a122ffc` | `hilbert_variation` (4.66 on a chart) |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_SdS.lean` | `ca4a122ffc` | `sds_background_on`, `EinG_sds_on`, `giS` |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Vacuity.lean` | `ca4a122ffc` | `varOK_trivial` (the analytic-class trap) |
| `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Matter.lean` | `ca4a122ffc` | the smooth-class port `VarOKs` (read for the class shape) |
| `closure_2026_12_11/FEQ1_field_equations/VERDICT.md` | `5d9e2a370b` | FEQ1's word: `matter_variation`, `total_variation`, `field_equations` |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_Defs.lean` | `5d9e2a370b` | `MBg`, `MVar`, `dSm`, `dStot`, `DmVal`, `lam0` |
| `closure_2026_12_11/FEQ1_field_equations/FEQ1_Main.lean` | `5d9e2a370b` | `total_variation` |
| `closure_2026_12_11/BHW1_hole_wide_chart/VERDICT.md` | `3b94fa967d` | BHW1's word on the wide chart |
| `closure_2026_12_11/BHW1_hole_wide_chart/BHW1.lean` | `3b94fa967d` | `UW`, `wide_background`, `wide_densities_zero`, `wide_total_stationary`, `horizon_variation` |
| `fable_independent_2026/lean_2026/BHS1/Stationary.lean` | `4f1eb516e7` | A7: `Var`, `VarOK`, `HilbertIntegrated`, `Jfl`, `Dfv`, `div_integral_zero`, the flux lemmas, `pd_eq_fderiv`, `ev_zero` |
| `fable_independent_2026/lean_2026/BHS1/Variations.lean` | `4f1eb516e7` | A5/A6: `X`, `pd`, `g`, `gi`, `vS`, `US`, `D6`, `j0`, `Ldens`, `Tm`, `ELg/ELP/ELlam`, `det_j0`, `Sg_j0`, `gl_j0`, `Gm_j0`, `A_j0`, `div_identity`, `sgcf` |
| `fable_independent_2026/lean_2026/BHS1/Covariant.lean` | `4f1eb516e7` | the same definitions at the A5 source (`pdT`, `wS`, `fS`, `US`) |
| `fable_independent_2026/lean_2026/BHS1/H/Bifurcation.lean` | `b4e0bc2931` | BHS1H A10: `Tp`, `Tm`, `bifurcation_path`, `no_limit_Tp`, `no_limit_Tm` |

Pins of the wider record read for orientation only (not imported, not cited as hypotheses):
`closure_2026_12_11/SPINE4_lean_foundations` row table (README), the S18 residual paragraph, and the
`closure_2026_12_10/DRV1_derivation_spine/RESULT.md` count quoted inside SPINE4's README.

Note on the two untracked sources: `closure_2026_12_11/SPINE4_lean_foundations/` is present in the shared
worktree but not in the tree of any commit (it is part of the record's working state). Its Lean file is compiled
from source by `build_s18.py` and its SHA-256 is pinned in `qw4_s18_anchors.out` together with every other
record source in the import closure, before and after the run.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
