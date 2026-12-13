# SOURCES — lane QW4_S14B_DOMAIN

Every record file read by this lane, with its pin. A pin is the last commit touching the path
in the shared repository (`git log -1 --format=%h -- <path>`) where the path is tracked.
Where the path is **untracked in the shared working tree** (the SPINE4 Lean tree and the
December SOB1 tree are not in the Git index at this base — the SPINE4 README's integrity
section records the same state), no commit pin exists; the file was read from the worktree
and is pinned by the SHA-256 of the exact bytes read. Content hashes are given for all files.

| file | pin | SHA-256 |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `1fbf00cdc6` | `f8ad731a47ca85ebf07eabc1795071d0aa943c0793ab50590dd251a91a948941` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S14B_DOMAIN/FROZEN_CRITERIA.md` | `185b18f8d6` | `3e6148202467d3668e0ef28208eeb96c465f21d0299c115dfd225def246762ea` |
| `closure_2026_12_11/SPINE4_lean_foundations/README.md` | worktree-only | `e65c09410412104e8281858cd50dc2b2a5d79ac77fcdd8c850fdeb4197c53011` |
| `closure_2026_12_11/SPINE4_lean_foundations/S14b/Representation.lean` | worktree-only | `371dbaba1dd80e8ee493b78a7a568fef518d47774446cddcb5600c81145e6b6e` |
| `closure_2026_12_11/SPINE4_lean_foundations/S14b/Medium.lean` | worktree-only | `e24f546058f3549fa8d1c45393ba2fed3b4598cd93c067cb5a3970b4968ddbd3` |
| `closure_2026_12_11/SPINE4_lean_foundations/S14b/ShellChain.lean` | worktree-only | `afdff53b8195b7266b553136e06bbfa2b21df88f4a13ab0624ef9462a247da3f` |
| `closure_2026_12_11/SPINE4_lean_foundations/S14b/PolarGap.lean` | worktree-only | `1c944cec307fc7d0fb4ce40a94fc602ced0691bbd50dccc0a43a16d6a37ffae9` |
| `closure_2026_12_11/SPINE4_lean_foundations/S14b/EuclideanRay.lean` | worktree-only | `7e813f5617956019b529f8c2d65c4aacc8ef44ff09c135f6da3569b77b39e896` |
| `deepseek_push/AGENTS_2026_12_10/SPINE3/S14b_formdomain.lean` | `0a081dc8fc` | `11bfc8f1fc24cdd3786d8516b55af759af9fbd3646cdaccef59261dd7abc1c0c` |
| `fable_independent_2026/lean_2026/SOB1/Torus.lean` | worktree-only | `ca1c6605bc5a650b5432f593e2af801c03b445afcb888af4c98d68ad4611408f` |
| `closure_2026_12_10/SOB1_sobolev_box/RESULT_A4.md` | untracked addendum (content hash) | `5cc1924142b264b2e075b113b2b06043516a43045bd156c51b9dae2e7c8e850f` |
| `neon_push/BRIEF_2026_12_11_HONEST_OPEN_ISSUES.md` | worktree-only | `5ae8f0c4569d24b88ba1591ea52658b446a5f1b411c008fc9b6fd9ad16482b0f` |
| `astra_63_push/CLOSURE.md` | `6d19b7f2a9` | `205aae01dcc87e73365b775fbcc2764d6f9fd0de88f394ef4efddbd041e2621e` |

## What each source supplied

- **BRIEF.md** — wave rules: pathspec commits, standard axioms only, zero sorry, printed
  hypotheses, lane words, termination line, footings never pooled.
- **FROZEN_CRITERIA.md** — the frozen question, C1–C10, failure rules, deliverable list
  (`185b18f8d6`).
- **SPINE4 README** — the verbatim S14b remaining obligation; the statement that the physical
  interpretation requires `J` and `Gr` to be the inclusion and weak gradient for the shell;
  the reproduction recipe used as the build template.
- **Representation.lean** — cited: the weak generator as the inverse of `J T⁻¹ J*`, with
  self-adjointness by the graph; imported unedited, its `operator`, `weakInverse`,
  `operator_selfAdjoint`, `operator_graph_iff` used by C4.
- **Medium.lean** — cited: the variable-medium pointwise bounds lift to `L²`; imported
  unedited, `medium`, `medium_ae`, `medium_bounds` reached through `ShellChain`.
- **ShellChain.lean** — cited: `chain_of_dense_form_domain` (the record's chain), invoked
  unedited in C4.
- **PolarGap.lean** — cited: the polar Poincaré bound with the `r² dr` weight; not re-proved
  or altered here.
- **EuclideanRay.lean** — cited: the Euclidean/polar change of variables on the shell; not
  re-proved or altered here.
- **S14b_formdomain.lean** (SPINE3) — `SPINE3.trace_eval_bound` reused unedited as the base
  of C5; `interval_cs` and `shell_graded_gap` noted as the record's radial inputs. Its
  `formDomain_zero` witness is exactly the zero-space defect C3/C4 exclude; it is *not* used
  as a hypothesis anywhere in this lane.
- **SOB1/Torus.lean** — the record tree's `FormDomain` Prop and `chain_of_isometry` reached
  by `ShellChain`; `FormDomain` itself is not instantiated by this lane.
- **RESULT_A4.md** — the T³ constant-media result (`SOB1 A4`, `3d3aa12ea6`) and the
  bounded-domain modulo-`FormDomain` row, quoted only as record context in REPORT §1.
- **neon brief** — §2 S14b: "On R³ there is no spectral gap. Wanted: a gapless health
  statement, for example a Hardy-type or dispersive bound, in place of the gap." This is the
  named next step O3; not attempted here.
- **CLOSURE.md** — §3's S14b remainder (galaxy multiplier, centre conservation, degeneracy
  bounds, propagation, full metric second variation, nonlinear stability); O5, untouched.

The 22 record modules in the build import closure (including `SOB1.Diag`, `DRV1.G8bChain` and
the `DRV1` base chain) were compiled from source and are hashed before/after in
`qw4s14b_anchors.out`; none was edited.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
