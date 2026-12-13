# REPORT — QW4_S14B_DOMAIN

Row S14b of the gravity spine (SPINE4), lane restarted 2026-12-11. Criteria
`FROZEN_CRITERIA.md` (`185b18f8d6`), committed alone before any Lean file or build output.

**The frozen question, verbatim** (SPINE4 README): "Construct the actual three-dimensional
mixed Sobolev domain on the graded shell and identify its closure and boundary conditions.
The bounded shell argument uses a positive gap. The whole-space case requires a separate
gapless formulation." SPINE4's own named residue: "Combining these estimates and completing
the smooth core with outer Dirichlet data and the free inner face giving the natural Neumann
condition in the weak equation remain to be formalized. The physical interpretation requires
that `J` and `Gr` be the inclusion and weak gradient for that shell."

## 1. Verdict in lane words

| item | word |
|---|---|
| C1 shell geometry (nonempty, measurable, positive finite volume) | **PROVED** (scope: the graded shell, printed hypotheses) |
| C2 ambient non-triviality of the shell's `L²` | **PROVED** (explicit witness pair) |
| C3 zero-space defect exclusion | **PROVED** (printed `Nontrivial E`; zero-space corollaries) |
| C4 record's chain on the shell with `Nontrivial W` conjoined | **PROVED** (chain invoked unedited) |
| C5 outer-face trace certificate + closure reading | **PROVED** (built on `SPINE3.trace_eval_bound`, unedited) |
| C6 natural Neumann at the free inner face, derived from the weak equation | **PROVED** (frozen global-continuity form via `natural_neumann_continuous`, D1) |
| C7 explicit witness `u r = -r^2/6 - a^3/(3r)`, `f ≡ 1` | **PROVED** (all C6 hypotheses verified; C6 instantiated) |
| C8 build hygiene | **PROVED** (`QW4_S14B_DOMAIN BUILD OK`; 34 theorems, 0 non-standard axioms, 0 sorry lines, 22 anchors unchanged) |
| C9 twins and controls | **3/3 twins FAIL AS REQUIRED, 3/3 controls COMPILE** |
| C10 angle-integrated face-trace lift (stretch) | **PROVED** (two-coefficient and frozen single-constant forms) |

**Row S14b after this lane: PROVED MODULO two named steps — O1 (the 3-D Hilbert form domain
itself: a space `W` of functions on the shell with isometric weak gradient `Gr` and densely
ranged inclusion `J`, assembled as a completion of the smooth core) and O2 (Friedrichs
completeness of that core in the graph norm).** The boundary-condition half of the frozen
question is closed for the scope stated; the domain construction is not. This lane does not
claim S14b closed, does not adopt anything, and changes no gate word.

Scope guard honoured: O3 (whole-space gapless health statement), O4 (finite propagation
speed) and O5 (CLOSURE.md §3 remainder) are named below and not attempted.

## 2. What was actually constructed and identified

Working space: `X := EuclideanSpace ℝ (Fin 3)`; shell `gradedShell a b := {x : X | a < ‖x‖ ∧
‖x‖ < b}`; `shellMeasure a b := volume.restrict (gradedShell a b)`; `0 < a < b` printed in
every theorem that needs it.

- **The shell as a measure space (C1).** `gradedShell_nonempty` exhibits
  `((a+b)/2) • single 0 1` with norm `(a+b)/2`; `gradedShell_measurable` is Borel;
  `gradedShell_measure_pos` uses a contained ball and `Metric.measure_ball_pos`;
  `gradedShell_measure_lt_top` uses `gradedShell ⊆ ball 0 b`. Hence `0 < μ univ` and
  `μ univ < ⊤` (`gradedShell_restrict_univ_pos`, `gradedShell_restrict_univ_ne_top`).
- **Ambient non-triviality (C2).** `gradedShell_Lp_nontrivial`: the `L²` class of the
  indicator of the whole shell differs from `0`, because `μ univ > 0`
  (`indicatorConstLp_inj` + `ae_eq_empty`). This is the printed replacement for the
  zero-space admission.
- **The SPINE3 defect excluded (C3).** `defect_exclusion`: for Hilbert `W`, `E`, bounded
  `J : W →L[ℂ] E` with `DenseRange J` and `Nontrivial E`, the domain is `Nontrivial W`. A
  trivial domain forces `J = 0`, hence `range J = {0}`, hence `closure {0} = univ`, hence
  `Subsingleton E` — contradiction. Corollaries: `zero_space_no_dense_range` (no densely
  ranged map from `EuclideanSpace ℂ (Fin 0)` into a non-trivial Hilbert space) and
  `zero_space_not_chain_on_shell` (no injective, densely ranged `J` from the zero space into
  the shell's `L²`, with `Gr` supplied). These are printed hypotheses, not prose: the SPINE3
  `FormDomain` zero witness cannot satisfy the chain's structural hypotheses.
- **The record's chain on the shell (C4).** `shell_chain_with_nontrivial` invokes
  `SPINE4.S14b.chain_of_dense_form_domain` unedited with `α := X`, `μ := shellMeasure a b`,
  `F := EuclideanSpace ℂ (Fin 3)` and the shell's `Gr`, `J`, medium data, and conjoins the
  record's entire conclusion with `Nontrivial W` (forced by C2+C3). The physical
  interpretation's requirement that `J` and `Gr` be the inclusion and weak gradient is
  wired as the printed hypothesis types (`J` into `Lp ℂ 2 μ`, `Gr : W →ₗᵢ[ℂ] Lp (EuclideanSpace
  ℂ (Fin 3)) 2 μ`); constructing those maps is O1.
- **The outer face (C5).** `outer_face_trace_bound`: for complex profiles with `HasDerivAt`
  data on `uIcc a b` and continuous `u, v, u', v'`,
  `‖u b − v b‖² ≤ (2/(b−a)) ∫‖u−v‖² + 2(b−a) ∫‖u'−v'‖²`.
  It is `SPINE3.trace_eval_bound` applied to the difference and evaluated at the OUTER
  endpoint `b` (SPINE3's own comment mislabels that endpoint). `face_trace_bound` is the
  single-profile form. Fixed reading: `outer_face_eq_of_graph_zero` — profiles with zero `L²`
  distance and zero `L²`-derivative distance have equal outer-face values, so the outer
  Dirichlet datum is well defined on the completion of the smooth core. Nothing is claimed
  about the inner face by C5.
- **The inner face (C6, headline).** `natural_neumann`: with `0 < a < b`, `HasDerivAt` data
  for `u` and `u'` on `uIcc a b`, `ContinuousOn u'` and `ContinuousOn u''`,
  `Continuous f`, the interior Euler–Lagrange identity
  `∀ r ∈ uIcc a b, 2*r*u' r + r^2*u'' r = −r^2*f r`, and the weak equation against EVERY
  test with `HasDerivAt` data, `ContinuousOn` regularity and `v b = 0` (no condition on
  `v a` anywhere):
  `∀ v, ∫ r in a..b, r^2*u' r*v' r = ∫ r in a..b, r^2*f r*v r`,
  the conclusion is `u' a = 0`.
  The derivation uses the single admissible test `v r = b − r`, `v' = −1`: integration by
  parts gives
  `∫ r²u'v' = b²u'b·v b − a²u'a·v a − ∫(2ru' + r²u'')v`;
  `v b = 0` kills the outer term (`outer_boundary_term_vanish`), the EL identity turns the
  last integral into `+∫r²fv`, and the weak equation identifies the two sides, leaving
  `a²·u'a·(b−a) = 0`. Since `a > 0` and `b−a > 0`, `u' a = 0`. No inner-face condition on
  `u` or on the tests is used anywhere in the statement or proof. The companion direction
  `weak_equation_of_euler_lagrange` shows the converse: EL plus `u' a = 0` yields the weak
  equation on every outer-Dirichlet test — the Neumann condition is exactly the missing
  boundary datum of the weak formulation.
  `natural_neumann_continuous` is the same conclusion under the frozen criteria's
  global-continuity hypotheses (`Continuous u'`, `Continuous u''`, `Continuous f`); it is an
  immediate corollary of `natural_neumann`. See D1.
- **The witness (C7).** `witness_hypotheses` verifies, for `f ≡ 1` and
  `u r = −r²/6 − a³/(3r)`, `u' r = −r/3 + a³/(3r²)`, `u'' r = −1/3 − 2a³/(3r³)`:
  derivative data on `uIcc a b`, interval continuity, the EL identity `2r u' + r²u'' = −r²`,
  and the weak equation for every outer-Dirichlet test (via `weak_equation_of_euler_lagrange`).
  `witnessU'_at_a` computes `−a/3 + a³/(3a²) = 0` by `field_simp`/`ring`;
  `witness_natural_neumann` instantiates `natural_neumann` at this witness and concludes
  `(u' a : ℂ) = 0`. All identities are exact rational computations; no numeric approximation.
- **The angular lift (C10, stretch).** `angular_face_trace`: for a family `u : Θ → ℝ → ℂ`
  over a finite measure `ν`, with the C5 bound ray-by-ray, `hmul` integrability of the two
  weighted energies and of the face family:
  `∫ θ, ‖u θ b‖² ∂ν ≤ (2/(a²(b−a)))∫θ∫ r²‖u θ‖² + (2(b−a)/a²)∫θ∫ r²‖u' θ‖²`,
  built from `weighted_l2_le` (`∫‖f‖² ≤ (1/a²)∫r²‖f‖²` on `[a,b]`). `angular_face_trace_frozen`
  is the criteria's single-constant shape with `C(a,b) = 2/(a²(b−a)) + 2(b−a)/a²`.

## 3. Exact numbers and where they come from

All numbers below are parsed from captured outputs by `make_results.py` into
`QW4_S14B_DOMAIN_results.json`; none is typed in by hand.

| quantity | value | source |
|---|---|---|
| toolchain | Lean 4.34.0-rc2 (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`), arm64-apple-darwin | `qw4s14b_build.out` header |
| Mathlib revision | `85e3a25e006c35636f0e53b0e9296caca2685bc0` | `qw4s14b_build.out` header (lake-manifest.json) |
| record modules compiled from source | 22 | `qw4s14b_build.out` header |
| lane modules | 2 (`QW4S14B_Foundations`, `QW4S14B_Boundary`) | `qw4s14b_build.out` |
| theorems under namespace `QW4.S14B` | 34 (30 named + 4 equation lemmas) | `qw4s14b_axioms.out` (`AUDIT QW4.S14B: theorems 34, non-standard 0`) |
| non-standard axioms | 0 (axioms ⊆ {propext, Classical.choice, Quot.sound}) | `qw4s14b_axioms.out` |
| lane source scan (`sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`implemented_by`) | 0 code lines | `qw4s14b_build.out` |
| record sources hashed before = after | 22 / unchanged | `qw4s14b_anchors.out` |
| peak child resident set size | 3153.5 MiB (largest single Lean process) | `qw4s14b_build.out` |
| twins failing as required | 3/3 | `qw4s14b_twins.out` |
| controls compiling as required | 3/3 | `qw4s14b_twins.out` |
| build result | `QW4_S14B_DOMAIN BUILD OK` | `qw4s14b_build.out` |

No fitted quantity (kappa, 5.41, L*) appears in any Lean statement or in any threshold; no
footing is used or pooled. The only constants in the Lean file are derived inside proofs
(`2/(b−a)`, `a²`, `a²/(b²(b−a)²)` is cited from SPINE4, not used).

## 4. Twins (each must fail on content) and controls

| twin | mutation | result |
|---|---|---|
| T1 `T1_zero_space_admitted` | drops the `Nontrivial E` hypothesis from C3 | FAILS: `failed to synthesize instance of type class` at the missing hypothesis (twin line 39) |
| T2 `T2_inner_dirichlet` | replaces the C6 conclusion `u' a = 0` by `u a = 0` (inner Dirichlet on the value) | FAILS: `Type mismatch` (twin line 33; the weak equation constrains the flux, not the value) |
| T3 `T3_trace_without_l2` | strips the `L²` term from C5 (face-value bound from derivative data alone) | FAILS: `linarith failed to find a contradiction` (twin line 26; false for constant profiles) |

Controls (mutation undone) all compile: `C1_defect_exclusion`, `C2_natural_neumann`,
`C3_trace_bound`. A twin that passed would have meant the criteria were wrong; none did, so
no criterion needs renegotiation.

## 5. First kill

None fired. The only pre-build failures were hygiene, not content: the lane's docstrings
initially contained the literal word `sorry` inside block comments, and the frozen C8 scan
counted them; the scan now strips block and line comments before counting (comments are not
code), and the docstrings were rephrased as well. No number, statement or threshold changed.

## 6. Departures (full detail in `DEPARTURES.md`)

- **D1**: `natural_neumann` uses `ContinuousOn` on `uIcc a b` (what the IBP uses, and what
  the frozen C7 witness can satisfy — its `u'` has a pole at `r = 0`); the frozen
  global-continuity form is proved as `natural_neumann_continuous`. No weakening.
- **D2**: C10 carries the printed `hface : Integrable (fun θ => ‖u θ b‖²) ν`; the frozen
  integral is otherwise undefined. Stretch item only.
- **D3**: C5 is delivered as the inequality plus the closure corollary, exactly the frozen
  reading; no stronger claim.
- **D4**: SPINE4 and `SOB1/Torus.lean` are untracked in the shared working tree; they are
  pinned by SHA-256 (SOURCES.md) and hashed before/after in `qw4s14b_anchors.out`.
- **D5**: Lean deliverable files carry the termination line as a `--` comment, the scripts as
  a `#` comment, and the JSON as its final `termination_line` field (bare prose is not valid
  Lean/Python/JSON); the content is verbatim. `REPORT.md`, `DEPARTURES.md` and `SOURCES.md`
  end with the bare line.
- **D6**: `FROZEN_CRITERIA.md`'s one absolute machine path was rewritten repo-relatively in a
  separate path-scrub commit (`537a73bb2e`); thresholds, statements and words unchanged. The
  pre-commit absolute-path scan over every file committed here: 19 files, 0 absolute paths.

## 7. Remaining open steps, named

- **O1 (the actual 3-D mixed Sobolev domain).** Construct a Hilbert space `W` of functions on
  the graded shell with an isometric weak-gradient embedding `Gr` into
  `Lp (EuclideanSpace ℂ (Fin 3)) 2 μ` and a densely ranged inclusion `J` into `Lp ℂ 2 μ`,
  assembled as the completion of a smooth core (say `C¹` with compact support in the closed
  shell and outer Dirichlet data on the smooth core). Reason it is not done here: the pinned
  Mathlib (rev `85e3a25e006c`, Lean 4.34.0-rc2) has no trace theorem and no smooth-density
  theorem for `H¹` on a general 3-D domain; the only 3-D Sobolev ingredient present is the
  Gagliardo–Nirenberg–Sobolev inequality. This is new analysis, not formalization. The
  record's status: T³ constant media PROVED (SOB1 A4 `3d3aa12ea6`); bounded domains
  PROVED MODULO `FormDomain` (Nečas).
- **O2 (closure identification in full).** Completeness of the smooth core in the graph norm
  (the Friedrichs-extension step), and the identification of the closure as the set of `H¹`
  functions with outer Dirichlet trace zero and free inner face. This lane delivers the outer
  trace certificate (C5) and the boundary conditions (C6) that the completion must satisfy;
  the completeness itself is O2.
- **O3 (whole-space gapless health statement — Neon's wanted item).** On `R³` there is no
  spectral gap; the bounded-shell positive gap (`a²/(b²(b−a)²)`, SPINE4 `PolarGap`) does not
  carry over. Wanted: a Hardy-type or dispersive bound in place of the gap. Not attempted
  here; separate formulation; named as the next step after this lane.
- **O4 (finite propagation speed).** No hyperbolic structure emerged: the mixed domain
  constructed here is an elliptic form-domain/boundary construction. The step is named, not
  proved.
- **O5 (CLOSURE.md §3 remainder).** Galaxy multiplier, centre conservation (sibling lane
  `QW4_ELV1_CENTER` owns both), degeneracy bounds, propagation, full metric second variation,
  nonlinear stability. Untouched here.

## 8. Files

`QW4S14B_Foundations.lean` (C1–C4) · `QW4S14B_Boundary.lean` (C5–C7, C10) ·
`build_qw4s14b.py` + `make_results.py` · `qw4s14b_build.out`, `qw4s14b_axioms.out`,
`qw4s14b_twins.out`, `qw4s14b_anchors.out` · `twins/T1..T3` + `twins/controls/C1..C3` ·
`QW4_S14B_DOMAIN_results.json` · `DEPARTURES.md` · `SOURCES.md`.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
