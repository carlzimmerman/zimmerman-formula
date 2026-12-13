# QW5_S2B_BUILD — SOURCES (every record file read, with its pin)

Lane QW5_S2B_BUILD, qwen_4_push wave 2026-12-12. Read-only; nothing outside this folder was
modified. Commit pins are `git log -1` at read time; "untracked" means no commit pins the bytes,
and the SHA-256 recorded is the anchor of what was actually compiled.

## Record and wave documents

| file | pin | what it fixes |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` (2026-12-11) | house rules, lane words, commit discipline, Lean build requirements |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` (2026-12-12) | the lane's dispatch: build the weak space, do not cite missing Mathlib |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S2B_WEAK/REPORT.md` | `8ed75104a4` (2026-12-11) | the predecessor's verdict and the O1–O9 floor list |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S2B_WEAK/DEPARTURES.md` | `8ed75104a4` (2026-12-11) | D1–D10 of the predecessor; T6/T7 frozen statements FALSE as written |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S2B_WEAK/FROZEN_CRITERIA.md` | `4b64143650` (cited in its REPORT) | the predecessor's frozen T1–T8 and O1–O9 |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/WEAK_EXISTENCE.md` | untracked at read time | the paper proof of weak existence; the energy `M(q) = int |q|^3/(a+|q|)` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/RESULT.md` | untracked at read time | S2b status: OPEN; the checkpoint `4db2d43d33` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` | untracked at read time; SHA-256 `7eb30630977f42cded4455eb2bedf6bb6f1fcc4dab09cb2e401fe2d362418b5b` | the record's exact profile `P`, flux `D`, `formB_flux_lower`, `formB_bregman_lower`, `formB_bregman_two_sided`, `formB_midpoint_gap` — compiled from source in this lane's build |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/WeightedCoercivity.lean` | untracked at read time | the refuted weighted quadratic estimate (not re-proposed) |

## Record Lean sources in the import closure (all compiled from source in this build)

| module | pin | SHA-256 |
|---|---|---|
| `fable_independent_2026/lean_2026/ELV1/Variation3.lean` | tracked | in `qw5_s2b_anchors.out` |
| `fable_independent_2026/lean_2026/DRV1/Law.lean` | tracked | in `qw5_s2b_anchors.out` |
| `fable_independent_2026/lean_2026/ELV1/FormB3.lean` | tracked | in `qw5_s2b_anchors.out` |
| `fable_independent_2026/lean_2026/DRV1/Lattice.lean` | tracked | in `qw5_s2b_anchors.out` |
| `fable_independent_2026/lean_2026/SOB1/Pointwise.lean` | `dc0b131080` (2026-12-10) | `634b8d8ae1462844c5c9d3c58bb1becec164caf7a3312cad0538a9b216e9b5ee` |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` | untracked; see above | `7eb30630977f42cded4455eb2bedf6bb6f1fcc4dab09cb2e401fe2d362418b5b` |

All six are anchored before and after the build in `qw5_s2b_anchors.out` (SHA-256 identical),
so the certificate is tied to the exact bytes compiled.

## Mathlib (pinned checkout, read directly)

- revision `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`fable_independent_2026/lean_2026/lake-manifest.json`).
- sources read for this lane, in the pinned checkout:
  `Mathlib/Topology/UniformSpace/AbstractCompletion.lean` (the `AbstractCompletion` structure and
  `extend`/`extend_unique`/`mapEquiv` universal property),
  `Mathlib/Topology/UniformSpace/Completion.lean` (the concrete Cauchy-filter completion,
  `cPkg`, `denseRange_coe`, `extension_unique`, `induction_on`),
  `Mathlib/Analysis/Normed/Group/Completion.lean` (`NormedAddCommGroup (Completion E)`),
  `Mathlib/Analysis/Normed/Module/Completion.lean` (`toComplₗᵢ`, `NormedSpace`),
  `Mathlib/Topology/Algebra/LinearMapCompletion.lean`
  (`ContinuousLinearMap.fromCompletion`, `fromCompletion_unique`, `toComplL`),
  `Mathlib/Analysis/Normed/Lp/WithLp.lean` and `ProdLp.lean`
  (`WithLp.toLp`, `WithLp.fstL`/`sndL`, `prod_norm_eq_add`),
  `Mathlib/Analysis/Normed/Lp/WithLp.lean` (`WithLp.instProdNormedAddCommGroup`),
  `Mathlib/MeasureTheory/Function/LpSpace/Basic.lean`
  (`MemLp.toLp`, `toLp_add`, `toLp_congr`, `Lp.coeFn_smul`, `Lp.eq_zero_iff_ae_eq_zero`),
  `Mathlib/MeasureTheory/Integral/IntegralEqImproper.lean`
  (`integral_mul_deriv_eq_deriv_mul_of_integrable`: integration by parts on the line),
  `Mathlib/MeasureTheory/Integral/IntervalIntegral/FundThmCalculus.lean`
  (`integral_deriv_eq_sub`), `Mathlib/MeasureTheory/Integral/Bochner/Set.lean`
  (`integral_Ioc_eq_integral_Ioo`, `setIntegral_mono_set`),
  `Mathlib/Topology/Algebra/Support.lean` (`tsupport_add`, `tsupport_smul_subset_right`),
  `Mathlib/Analysis/Calculus/BumpFunction/FiniteDimension.lean` (`ContDiffBump`),
  `Mathlib/Topology/Algebra/Module/Basic.lean` (`Submodule.topologicalClosure` — checked, not
  needed: the completion route suffices).

Nothing was assumed about Mathlib beyond these read declarations; the remark in the frozen
criteria ("do not cite trace/mollifier theorems that do not exist") is respected: the lane
builds its own space and cites only the completion and `L^p` API it read.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
