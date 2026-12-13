# QW5_WSEQ — SOURCES

Lane QW5_WSEQ, qwen_4_push wave 2026-12-12. Information only: adopts nothing, changes no gate
word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Every file this lane read is listed with its commit pin (the commit that last wrote it, on branch
`main`). Read-only refs are marked; nothing outside `QW5_WSEQ/` was written.

## 1. Wave and lane brief

| file | pin | use |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | shared brief: house style, commit discipline, deliverables, lane words |
| `qwen_4_push/AGENTS_2026_12_11/WAVE_STATUS.md` | `f1bc3ef2b5` | wave-4 board (context only) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | wave-5 dispatch; row S2b and the successor lane QW5_WSEQ |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `28a211c376` (content first landed `262f4b1607`) | the state of the record: `WeakSeqCompact` "alone for S2b", QW5_WSEQ dispatched |

## 2. Read-only reference lanes

| file | pin | use |
|---|---|---|
| `QW5_S2B_CLOSE/REPORT.md` | `ea58fb92c4` (`b0902d7bc6` docs) | the residual's provenance, its §3 statement and its D3 reading |
| `QW5_S2B_CLOSE/QW5C_Min.lean` | `ea58fb92c4` | the imported `def WeakSeqCompact` and `existsUniqueMin_of_weakSeqCompact` — this lane proves the former and applies the latter |
| `QW5_S2B_CLOSE/QW5C_WLSC.lean`, `QW5C_Poincare.lean`, `QW5C_Mid.lean` | `ea58fb92c4` | import closure only (read for signatures: `Qfun`, `Qfun_coercive`, `Qfun_subgrad`, `poincare_H`, `grad_injective`, `strictConvexQ`) |
| `QW5_S2B_CLOSE/build_qw5s2b_close.py` | `ea58fb92c4` | template for `build_qw5wseq.py` (module index, off-`LEAN_PATH` build, axiom walk, twins/controls, anchors) |
| `QW5_S2B_CLOSE/FROZEN_CRITERIA.md` | `4ba9ff6d80` | the frozen words and the residual's exact definition |
| `QW5_S2B_BUILD/QW5S2B_Space.lean` | `45bb388021` | `μΩ`, `Ambient`, `GraphSpace`, `H`, `emb`, `emb_norm`, `fstL`/`sndL`, `toH`, `denseRange_toH` |
| `QW5_S2B_BUILD/QW5S2B_Floor.lean` | `45bb388021` | `ExistsUniqueMin`, `WLSC`, `StrictConvexQ`, `MidpointGap`, `PoincareTest` |
| `QW5_S2B_BUILD/QW5S2B_Energy.lean` | `45bb388021` | `Qfun`, `phidens` (for `existsUniqueMin_witness`) |
| `QW5_S2B_BUILD/QW5S2B_Witness.lean` | `45bb388021` | `bumpCC`/`bumpCC_ne_zero` (cited in REPORT §7 for the non-triviality boundary; not imported) |
| `QW5_S2B_BUILD/build_qw5s2b.py`, `qw5_s2b_build.out` | `45bb388021` / `67db71b7c1` | the BUILD lane's build statistics, compared against this lane's (D7) |
| `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean` | record (`SPINE4`, read via the build closure) | `SOB1.Coef`, the record's `Pf`/`Df` and the Bregman primitives used by `QW5C_*` |

## 3. Pinned Lean/Mathlib (read from disk, not assumed)

| item | pin |
|---|---|
| toolchain | `leanprover/lean4:v4.34.0-rc2`, commit `6a10ac8c22beadecabdbb0919c2b50214762f91d` (`lean-toolchain`, `lean --version` in `qw5wseq_build.out`) |
| Mathlib source tree | `.lake/packages/mathlib` at `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`, printed in `qw5wseq_build.out`) |
| other packages | `plausible d9598f07…`, `LeanSearchClient ba67e21…`, `importGraph d882302…`, `proofwidgets a8acbfd…`, `aesop 18889de…`, `Qq 507746a…`, `batteries d54dddc…`, `Cli ab3a82d…` |

Mathlib files read (all under `Mathlib/`, `file:line` as cited in `REPORT.md` §3):

- `Analysis/Normed/Module/WeakDual.lean` — `isCompact_of_bounded_of_closed` (239),
  `isCompact_closedBall` (269), `isCompact_polar` (313), `metrizable_of_isCompact` (340),
  `isSeqCompact_of_isBounded_of_isClosed` (350), `isSeqCompact_closedBall` (369), and the stale
  TODO at 94–95;
- `Topology/Algebra/Module/Spaces/WeakDual.lean` — `eval_continuous` (172), `WeakSpace` (201),
  `toWeakSpace` (253), `toWeakSpaceCLM` (258);
- `Analysis/LocallyConvex/WeakSpace.lean` — `Convex.toWeakSpace_closure` (42),
  `toWeakSpace_closedConvexHull_eq` (62);
- `Analysis/Normed/Module/DoubleDual.lean` — `inclusionInDoubleDualWeak` (115),
  `isEmbedding_inclusionInDoubleDualWeak` (132), `isCompact_closure_of_isBounded` (145);
- `Analysis/Normed/Operator/Completeness.lean` — `isCompact_image_coe_closedBall` (156);
- `Analysis/InnerProductSpace/Dual.lean` — `toDualMap` (66), `toDual` (135),
  `toDual_apply_apply` (174), `toDual_symm_apply` (177);
- `Analysis/InnerProductSpace/Completion.lean` — `UniformSpace.Completion.innerProductSpace` (89);
- `Analysis/InnerProductSpace/Subspace.lean` — `Submodule.innerProductSpace` (36),
  `Submodule.coe_inner` (39);
- `Analysis/InnerProductSpace/ProdL2.lean` — `WithLp.instProdInnerProductSpace` (32),
  `WithLp.prod_inner_apply` (47);
- `Analysis/InnerProductSpace/OfNorm.lean` — `InnerProductSpaceable` (70), `inner_` (91),
  `InnerProductSpace.ofNorm` (207), `nonempty_innerProductSpace` (224) (located, not used — D1);
- `MeasureTheory/Measure/SeparableMeasure.lean` — `Measure.MeasureDense` (91),
  `class IsSeparable` (339), `isSeparable_of_sigmaFinite` (352),
  `instance [CountablyGenerated X] [SFinite μ]` (382), `Lp.SecondCountableTopology` (427);
- `MeasureTheory/Measure/Typeclasses/SFinite.lean` — `class SFinite` (33),
  `instance [SFinite μ] (s : Set α) : SFinite (μ.restrict s)` (75);
- `MeasureTheory/Constructions/BorelSpace/Basic.lean` — `instance [MeasurableSpace α] [BorelSpace α]
  [SecondCountableTopology α] : CountablyGenerated α` (210);
- `Topology/Bases.lean` — `class SeparableSpace` (333), `denseSeq` (355),
  `SeparableSpace.of_denseRange` (370), `DenseRange.separableSpace` (378),
  product instance (410), `isSeparable_univ_iff` (571);
- `Topology/Metrizable/Basic.lean` — `IsSeparable.separableSpace` (198);
- `Topology/Defs/Sequences.lean` — `def IsSeqCompact` (71);
- `Topology/Sequences.lean` — `IsCompact.isSeqCompact` (288), `IsSeqCompact.exists_tendsto` (349);
- `Analysis/Normed/Lp/ProdLp.lean` — `prod_norm_eq_add` (292), `prodContinuousLinearEquiv`
  (`WithLp` product equivalence used in `separableSpace_ambient`), `instProdNormedSpace` (993);
- `Analysis/Normed/Lp/WithLp.lean` — `toLp`/`ofLp` and their `[simp]` lemmas (98–175);
- `MeasureTheory/Function/L2Space.lean` — `instance innerProductSpace` (190), `L2.inner_def`.

## 4. Inventory commands (rerunnable; results in REPORT §3)

Run from `.lake/packages/mathlib`:

    grep -rn -i "eberlein\|smulian\|šmulian" Mathlib/ --include=*.lean        # no hits
    grep -rn -i "reflexive" Mathlib/ --include=*.lean | head                  # relations only
    grep -rn "isCompact_closedBall\|isSeqCompact_closedBall\|isCompact_polar" Mathlib/
    grep -rn "eval_continuous" Mathlib/Topology/Algebra/Module/Spaces/WeakDual.lean
    grep -rn "toDual\b" Mathlib/Analysis/InnerProductSpace/Dual.lean
    grep -rn "SeparableSpace" Mathlib/MeasureTheory/ Mathlib/Topology/Bases.lean
    grep -rn "IsSeparable" Mathlib/MeasureTheory/Measure/SeparableMeasure.lean

The claims about the *record* tree's use of Eberlein–Šmulian come from
`grep -rn -i "eberlein\|smulian" qwen_4_push closure_2026_12_11`, which returns only the
`QW5_S2B_CLOSE` REPORT and the wave-5 status board — i.e. the previous lane's residual statement,
not a Mathlib theorem.

## 5. This lane's own commits

| commit | content |
|---|---|
| `85f427486b` | `FROZEN_CRITERIA.md`, alone, before any Lean file, script or number |
| (result commit, see REPORT) | Lean modules `QW5W_Hilbert`, `QW5W_Instances`, `QW5W_Seq`, `QW5W_Min`; `build_qw5wseq.py`; `qw5w_numbers.py`; captures; `QW5_WSEQ_results.json`; `twins/` + `twins/controls/`; `REPORT.md`, `DEPARTURES.md`, `SOURCES.md` |

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
