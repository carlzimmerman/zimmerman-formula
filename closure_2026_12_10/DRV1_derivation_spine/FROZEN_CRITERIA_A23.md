# DRV1 addendum A23: frozen criteria (grade two qwen_4_push lanes: QW5_S2B_MULTID and QW5_B7_LAMBDA)

Carl's decision (2026-12-12). Written and committed alone, before any edit of SPINE.md or RESULT.md for A23.
Information only: adopts nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED; footings never
pooled. The criteria of A9 and A14 to A22 are frozen and not edited. No new word.

## 1. Inputs
- `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/` (13 QWMD_*.lean modules) and its record imports
  (`QW5_S2B_BUILD/QW5S2B_Phi.lean`, `closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean`, SOB1, ELV1, DRV1).
- `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/QW5B7_Lambda.lean` and its record import `BHS1.H.Covariant`.
- Both are untrusted third-party lanes: read, never edited.

## 2. Checks (all must hold, else no row text changes)
- C1 Build from source: every module in the import closure compiled from its .lean file in dependency order into an
  empty scratch output folder, with the repo's pinned toolchain and Mathlib (`lake env` of `fable_independent_2026/lean_2026`),
  no prebuilt record or lane .olean on the path. Pass: every module exit 0, no `error` or `sorry` line.
- C2 Axioms: a metaprogram collects the axioms of every theorem whose module is one of the lane modules. Pass: every
  axiom set within {propext, Classical.choice, Quot.sound}; count reported.
- C3 Flux: the S2b energy is form B's (`SOB1.Coef.Pf`, built on form B's mu), not the deep-MOND cube.
- C4 Scope read from the Lean statements, not from the lane's REPORT.

## 3. Words
- If C1 to C4 hold: S2b gains a sub-statement, outside the counts: existence and uniqueness of the minimiser of form B's
  energy minus any continuous linear source on every bounded measurable domain (d >= 2; interval for d = 1). The S2b
  row stays OPEN (R^3 existence; the minimiser-to-weak-equation link on non-box domains is not checked by A23).
- If C1 to C4 hold: S18 gains a sub-statement, outside the counts: the Lambda > 0 horizon structure. S18 stays OPEN.
- Counts unchanged under every outcome. SPINE CLOSED stays NO.
