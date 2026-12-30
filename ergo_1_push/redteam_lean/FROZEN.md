# FROZEN — red-team audit criteria for the ERGO1 Lean certificate

Written before the audit's numerical checks and before any verdict. Scope: only
`ergo_1_push/redteam_lean/`. The original certificate is read-only here.

## What is being audited

* `ergo_1_push/lean/GravityFirstPrinciples.lean` — sha256
  `0a731a927279a6e5a4a9f33e4f403321ca9e158df7f82accffa0bd484add43fa`
  (matches `redteam_lean/GravityFirstPrinciples.lean`, a byte-identical copy).
* `ergo_1_push/lean/GravityMUTATE.lean` — sha256
  `c3bf4a69ed3225c0ca3bbf9584a0bdf2cfb5f7845dcd164105c525eeae14badb`
  (byte-identical copy in `redteam_lean/`).
* Prose claims: `FIRST_PRINCIPLES.md`, `FALSIFIERS.md`, `README.md`, `premises.json`.
* Prior work in the same repository, searched for the four items named in the
  brief (CalmCeiling / one-scale ceiling / general-b free-energy family / exact
  shell ratio) and for the static law, BTFR, edge and `kappa` results.

The build is independent: `redteam_lean/rebuild.py` (not `lean/build.py`) runs
`elan which lean`, takes `LEAN_PATH` from `lake env printenv LEAN_PATH` in
`fable_independent_2026/lean_2026`, compiles the copied sources into
`redteam_lean/build_tmp`, and writes full stdout/stderr and exit codes to
`redteam_lean/capture/`.

## The 34 theorem declarations (33 are `#print axioms`-captured)

Counted from the file: 34 `theorem` declarations. 33 are in the `#print axioms`
block (`calmRoot_zero` is not), matching the claim "33 captured theorems" but
not "33 theorem statements in the file". Every declaration is audited.

## Criteria, applied to every theorem statement

**(a) Unstated physical assumptions.** Does the formal statement need a premise
that a physicist would need to accept, and is that premise absent from both the
Lean hypotheses and `premises.json`? Check especially the mass↔pull bookkeeping
behind "shell", the circular-orbit and Newtonian readings, and the
`g_c = D0 a0` threshold.

**(b) Tautological or vacuous selection.** Is the selection theorem
`ceiling_iff_b_eq_one` a statement whose truth is independent of the family's
content, a relabelling/normalisation, or an actual restriction? Is
`CalmCeiling` satisfiable? Are any conclusions already assumed in a hypothesis
or true for all `b`?

**(c) Correct use of the one-scale ceiling.** Trace both directions of
`ceiling_iff_b_eq_one`: are the two bounds (6),(7) the right ones, are the
contradiction witnesses `g_N` in the right domain, is the `b = 1` approach
bound correct, and does the master chain use the ceiling at the same object
(physical `g_c` vs `calmRoot`) that its definition names?

**(d) Theorem vs prose.** For each formula in `FIRST_PRINCIPLES.md`,
`FALSIFIERS.md` and `README.md`, does the Lean statement have the same domain,
quantifiers, hypotheses and conclusion? Flag any claim attributed to Lean that
is actually an unproved reading or a Python check.

**(e) a0-line exclusion and BTFR.** Is `A0Line` the repository's a0-line
(`g^2 = g_N^2 + a0 g_N`)? Are the form-B and a0-line crossed relations and
`v^4` formulas algebraically right? Is `formB_not_a0line` a real exclusion? Do
the F1 table values follow?

**(f) Non-vacuity witnesses.** Substitute the witness values into every
conjunct of the existential conclusion, independently of the Lean proof.

## Novelty tests

Search the repository for each element separately, record the earliest/nearest
prior file with a line number, and classify:

* existed before this commit (same theorem or formula),
* existed in a sibling lane opened earlier the same day,
* genuinely new to the repository,
* claimed new but actually a restatement of a prior definition.

Chronology evidence: git commit time for ERGO1 (`e73f8b897f`), mtimes, and
whether a prior file is tracked by git. "Priority" here means repository
priority only; no external-priority claim is made.

## Known-answer arithmetic tests (frozen)

1. `calmRoot` satisfies the balance residual to < 1e-13 on a grid of
   `(a0, b, g_N)`.
2. `calmRoot(a0,b,g_N) - a0/b` → 0 as `g_N` → ∞; the ceiling at `a0` holds for
   `b=1` only, checked by direct numerical search over `b`.
3. `formB` and a0-line crossed relations hold exactly; no `g_N>0` solves both.
4. Edge formulas `g_N = a0 D0^2/(1-D0)`, `g = a0 D0/(1-D0)`,
   `gc/gN = (1-D0)/D0`.
5. `(1-D0)/D0` at `D0=0.0741`; edge radii at the two footings; fractional
   differences from the record's `48/44`, `155/141` kpc.
6. `kappa` from the P4 equations; `a0 = cH/Z` with `Z=2 sqrt(8 pi/3)`; the
   Kottler lapse at `r_s`; the `x = r_s sqrt(Lambda) = sqrt(8 pi)` identity.
7. Both non-vacuity witnesses.

## Severity scale for findings

* **critical** — a theorem is false, a proof unsound, or a required premise is
  unsatisfiable; certificate invalid.
* **high** — a load-bearing claim (selection, "exact", "shell mass",
  "non-tautological", novelty) is materially overstated or rests on an
  unstated physical assumption; the algebra survives.
* **medium** — a domain/quantifier mismatch, a weak or redundant test, an
  ambiguity in a load-bearing term.
* **low** — presentation, counts, redundant hypotheses, cosmetic arithmetic.

Termination: red-team audit; no adoption; no gate word; original files untouched.
