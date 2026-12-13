# QW4_S14B_DOMAIN — frozen criteria (committed ALONE, before any script, number, Lean file or build output)

Lane folder: `qwen_4_push/AGENTS_2026_12_11/QW4_S14B_DOMAIN/`. Repo: the shared repository root (all paths below repo-relative), branch `main` (shared). Wave brief: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (commit `1fbf00cdc6`).

## 0. Disclosure before the freeze

One read-only reconnaissance probe was run before this file was committed: `closure_2026_12_11/SPINE4_lean_foundations/S14b/Representation.lean` was compiled from source into a throwaway `mktemp` folder outside the repo (toolchain Lean 4.34.0-rc2, Mathlib rev `85e3a25e006c`), confirming the SPINE4 README recipe works and printing `#print axioms` = `[propext, Classical.choice, Quot.sound]`. Nothing from that probe is committed as a result; no number was produced. Record files read (pins in SOURCES.md): the wave BRIEF, SPINE4 README, `S14b/{Representation,Medium,ShellChain,PolarGap,EuclideanRay}.lean`, `deepseek_push/AGENTS_2026_12_10/SPINE3/S14b_formdomain.lean`, `SOB1/Torus.lean` (`FormDomain`, `chain_of_isometry`), `SOB1/Space.lean`, `astra_63_push/CLOSURE.md` §3, `neon_push/BRIEF_2026_12_11_HONEST_OPEN_ISSUES.md` §2, `qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md` B3, `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` + twins pattern.

## 1. The frozen question

Row S14b of the gravity spine. Verbatim remaining obligation (SPINE4 README): "Construct the actual three-dimensional mixed Sobolev domain on the graded shell and identify its closure and boundary conditions. The bounded shell argument uses a positive gap. The whole-space case requires a separate gapless formulation." SPINE4's own named residue: "Combining these estimates and completing the smooth core with outer Dirichlet data and the free inner face giving the natural Neumann condition in the weak equation remain to be formalized. The physical interpretation requires that `J` and `Gr` be the inclusion and weak gradient for that shell."

Defect not to inherit (SPINE4 integrity review of `deepseek_push/AGENTS_2026_12_10/SPINE3/S14b_formdomain.lean`): its `FormDomain` could accept the zero space (`formDomain_zero`, labelled vacuous), and a planted CLOSED verdict with a compensating verdict swap survived a static validator. Therefore: **every nonemptiness / dense-range / positive-volume hypothesis this lane uses must appear as a printed Lean hypothesis in the theorem statement, never as prose.**

## 2. Scope guard

Owned HERE, and only here: the mixed Sobolev domain on the graded shell — its boundary conditions (outer Dirichlet essential, inner natural Neumann), the closure/trace certificate that identifies them, and the zero-space defect exclusion wired into the SPINE4 chain interface. Named OPEN and NOT proved here (each gets an exact reason in REPORT.md):

- O1. The full three-dimensional construction: an actual Hilbert space `W` of functions on the shell with isometric weak-gradient embedding `Gr` and densely ranged inclusion `J` into `L²(shell)`, assembled as a completion of a smooth core. Reason: the pinned Mathlib (rev `85e3a25e006c`, Lean 4.34.0-rc2) has no trace theorem and no smooth-density theorem for `H¹` on a general 3-D domain; the only 3-D Sobolev ingredient present is the Gagliardo–Nirenberg–Sobolev inequality (`Mathlib.Analysis.FunctionalSpaces.SobolevInequality`). Constructing it would be new analysis, not formalization.
- O2. Closure identification in full: completeness of the smooth core in the graph norm (the Friedricks-extension step). The lane delivers the trace-certificate half (C5) and names the rest.
- O3. Whole-space gapless health statement (Hardy-type or dispersive bound in place of the spectral gap — Neon's wanted item). Separate formulation; next step after this lane, per the steer of 2026-12-11.
- O4. Finite propagation speed. This lane establishes NO hyperbolic structure (the mixed domain is an elliptic form-domain construction); per the steer, the step is named, not proved.
- O5. CLOSURE.md §3 remainder: galaxy multiplier, centre conservation (sibling lane `QW4_ELV1_CENTER` owns both), degeneracy bounds, propagation, full metric second variation, nonlinear stability. Untouched here.

House style standing: kappa = 1/2, the share 5.41 and L* are FITTED, never derived; Rule 6 ADOPTED; P14/P16 postulates pending screen selection; footings never pooled (canonical a0 = 9.3603e-11 m/s², alt a0 = 1.1312e-10 m/s²). This lane quotes NO fitted number and pools NO footing: it is pure functional-analytic geometry and boundary analysis; every constant that appears (2/(b−a), a², the witness identities) is derived inside the proofs or cited from the record with its file.

Words used, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED / NOT EVALUATED / STATEMENT FALSE. Claim closure only for the scope actually established. A negative result is a deliverable.

## 3. Frozen checks (thresholds stated separately from measured values)

Notation: `X := EuclideanSpace ℝ (Fin 3)`; `shell a b := {x : X | a < ‖x‖ ∧ ‖x‖ < b}`; μ := `volume.restrict (shell a b)`; namespace `QW4.S14B`. Rays: profiles `u, u', u'' : ℝ → ℝ` (and `ℂ` where stated) with FTC data on `uIcc a b`.

- **C1 shell geometry.** With hypotheses `(ha : 0 < a) (hab : a < b)` PRINTED: (i) `shell a b` Nonempty with an explicit witness; (ii) `MeasurableSet (shell a b)`; (iii) `0 < μ univ` and `μ univ < ⊤`. Threshold: all three theorems compile, standard axioms, zero sorry.
- **C2 ambient nontriviality.** Under C1 hypotheses: `Nontrivial (Lp ℂ 2 μ)` with an explicit witness pair. Threshold: compiles; this is the printed replacement for the zero-space admission.
- **C3 defect exclusion.** For any Hilbert `W`, bounded `J : W →L[ℂ] E`, `DenseRange J`, `Nontrivial E` ⊢ `Nontrivial W`; corollary: the zero-space supply cannot satisfy the SPINE4 chain hypotheses on the shell (hypotheses printed, not prose). Threshold: compiles.
- **C4 chain bridge.** `SPINE4.S14b.chain_of_dense_form_domain` (imported from `closure_2026_12_11/SPINE4_lean_foundations/S14b/ShellChain.lean`, unedited) invoked with shell-specialised types, every hypothesis printed, and the conclusion conjoined with `Nontrivial W` from C2+C3. Threshold: compiles; demonstrates the defect exclusion travels with the record's chain.
- **C5 outer-face trace certificate (closure identification ingredient).** For FTC-data complex profiles `u, v` with derivatives `u', v'` on `uIcc a b`, `a < b`:
  `‖u b − v b‖² ≤ (2/(b−a))·∫‖u−v‖² + 2(b−a)·∫‖u'−v'‖²` (built on SPINE3 `trace_eval_bound`, reused unedited). Reading fixed in advance: face evaluation at the OUTER face is Lipschitz in the graph norm, so the outer Dirichlet set is closed under graph-norm limits — the boundary condition survives completion of the smooth core. Threshold: compiles; reading matches the inequality's shape (no stronger claim made).
- **C6 natural Neumann derivation (headline).** Hypotheses ALL printed: `(ha : 0 < a) (hab : a < b)`; regularity `u, u', u''` with `HasDerivAt` data on `uIcc a b`, `Continuous u'`, `Continuous u''`, `Continuous f`; interior Euler–Lagrange identity `∀ r ∈ uIcc a b, 2*r*u' r + r^2*u'' r = −r^2*f r`; weak equation against EVERY outer-Dirichlet test (tests `v` with FTC data and `v b = 0`; the inner face is FREE — no condition on `v a` anywhere in the statement): `∀ v, ∫ r in a..b, r^2*u' r*v' r = ∫ r in a..b, r^2*f r*v r`. Conclusion: `u' a = 0`, equivalently (corollary) flux `a^2 * u' a = 0` — the natural (Neumann) condition at the free inner face, DERIVED from the weak equation, not imposed. Companion identity (printed): the outer boundary term `b^2*u' b*v b` vanishes identically on tests because `v b = 0` — the asymmetry that makes the outer condition essential (Dirichlet data) and the inner one natural. Threshold: compiles; the derivation must not smuggle any inner-face condition on `u` or on tests.
- **C7 explicit witness for C6.** With `f ≡ 1`, `u r = −r^2/6 − a^3/(3r)`, `u' r = −r/3 + a^3/(3r^2)`, `u'' r = −1/3 − 2a^3/(3r^3)`: all C6 hypotheses verified (including `u' a = 0` by computation: `−a/3 + a^3/(3a^2) = 0`), and C6 instantiated at this witness. Threshold: compiles; witness data are definitional equalities checked by `field_simp`/`ring`, no numeric approximation anywhere.
- **C8 build hygiene.** Build from source into an EMPTY folder outside the repo, record lake-build folder OFF the search path (pattern `closure_2026_12_11/SLP1_radial_slip/build_slp1.py`, REPO depth three levels: `LANE/../../..`); `#audit_axioms QW4.S14B` over every theorem under the namespace: axioms ⊆ {propext, Classical.choice, Quot.sound}; source scan: zero `sorry|admit|native_decide|implemented_by|axiom|unsafe` code lines in lane modules; anchors: SHA-256 of every record source in the import closure unchanged before = after; peak child resident set size reported. Threshold: `QW4_S14B_DOMAIN BUILD OK` printed only if every item holds.
- **C9 twins and controls.** Three mutants, each MUST FAIL with an error inside its own twin file (never an import/object-file error): T1 drops the `Nontrivial E` hypothesis from C3 (zero-space admission); T2 replaces the C6 conclusion `u' a = 0` by `u a = 0` (Dirichlet on the inner-face VALUE in place of natural Neumann on the flux — the brief's named mutation); T3 strips the `L²` term from C5 (face-value bound asserted from derivative data alone — the closure/trace claim without its completing input). Three controls (mutations undone) MUST COMPILE. Threshold: 3/3 twins fail, 3/3 controls compile. A twin that passes means these criteria were wrong — say so in DEPARTURES.md.
- **C10 stretch (non-sinking).** Angle-integrated face-trace lift: for a family of rays `u θ`, `θ : Θ`, over `[IsFiniteMeasure ν]`, with the C5 bound at each ray and weight adjustment `r ≥ a` on `[a,b]`: `∫ θ, ‖u θ b‖² dν ≤ C(a,b)·(∫θ ∫ r²‖u θ‖² + ∫θ ∫ r²‖u θ'‖²)`. PASS adds credit; an honest FAIL is recorded and the lane stands on C1–C9.

## 4. Failure rules

1. Any `sorry`, any non-standard axiom, any edit to a record file, any absolute repo path inside a committed output, any pooled footing or quoted fitted constant: lane FAILED, reported as such.
2. Any twin that compiles: criteria declared wrong in DEPARTURES.md; no silent patching.
3. Fabricated numbers: fatal. No number enters the record without a rerunnable script; this lane's numbers are exact symbolic identities only.
4. Sibling friction: `index.lock` polled in a bounded loop, never deleted while live; before every commit `git diff --cached --name-status`, unstage anything foreign; if a sibling's edit to a shared file appears mid-run, stop editing that file and reconcile in REPORT.md.
5. Termination line, verbatim, at the end of every deliverable file:
   `qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.`

## 5. Deliverables

FROZEN_CRITERIA.md (this file, committed alone first) · QW4S14B_Foundations.lean · QW4S14B_Boundary.lean · build_qw4s14b.py · twins/ + twins/controls/ · captured .out files (qw4s14b_build.out, qw4s14b_axioms.out, qw4s14b_twins.out, qw4s14b_anchors.out) · QW4_S14B_DOMAIN_results.json · REPORT.md · DEPARTURES.md · SOURCES.md. Scratch stays in `_scratch/` (not committed). Result commit lands on top only when the run is complete.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
