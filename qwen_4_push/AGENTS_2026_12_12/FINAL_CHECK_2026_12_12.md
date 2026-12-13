# FINAL_CHECK_2026_12_12 — the two-file Lean run

Purpose: the cheapest real check of two Qwen lanes, with no subagents and no new code:
run Lean on `QW5_S2B_MULTID` and on the black-hole Λ > 0 module `QW5_B7_LAMBDA`, and confirm
two things: (1) standard axioms only, (2) form B's flux.

Run of record: the lanes' own builders, compiled from source into an EMPTY folder outside the
repository, the record's lake build folder OFF `LEAN_PATH`; Lean 4.34.0-rc2, Mathlib
`85e3a25e006c`; one Lean process at a time.

    python3 qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/build_qwmd.py <empty-out>
    python3 qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/build_qw5b7.py <empty-out>

## 1. Standard axioms only

- `QW5_S2B_MULTID`: **BUILD OK**. Every module exit 0, errors 0, sorry-warnings 0
  (the 1-3 plain warnings per module are the recorded [simp]-style warnings, not sorries).
  Axiom audit over the namespace: **theorems 150, non-standard 0**; every line exactly
  `[propext, Classical.choice, Quot.sound]` (`qwmd_axioms.out`).
- `QW5_B7_LAMBDA`: **BUILD OK**. `BHS1.H.Covariant` exit 0 52.2 s; `QW5B7_Lambda` exit 0
  14.0 s; errors 0, sorry-warnings 0. Audit: **theorems 82, non-standard 0**; every line
  exactly `[propext, Classical.choice, Quot.sound]` (`qw5b7_axioms.out`).

Probe on the same `LEAN_PATH` (`#print axioms`, exit 0):

    Spine4.S2b.formB_flux_lower                    [propext, Classical.choice, Quot.sound]
    QW5.S2bMulti.existsUniqueMin_of_bounded        [propext, Classical.choice, Quot.sound]
    QW5.S2bMulti.poincareTest_of_three_le          [propext, Classical.choice, Quot.sound]
    QW5.S2bMulti.existsUniqueMin_cube              [propext, Classical.choice, Quot.sound]
    QW5.S2bMulti.existsUniqueMin_of_weakSeqCompact [propext, Classical.choice, Quot.sound]

## 2. Form B's flux

`S2b.FormB` compiled in this run: exit 0, 4 s, errors 0, sorry-warnings 0. Its public flux
theorem, axiom-checked above:

    formB_flux_lower (K : SOB1.Coef) (p q : E) :
      K.c / K.a0^2 * (‖p - q‖^3 / (K.a0 + ‖p - q‖)) ≤
        inner ℝ (K.Df p - K.Df q) (p - q)

— the exact form B flux has a uniform lower bound with cubic growth near zero
(`closure_2026_12_11/SPINE4_lean_foundations/S2b/FormB.lean`, namespace `Spine4.S2b`).

## 3. Consequences

- **The S2b row is CLOSED ON BOUNDED DOMAINS** (scope: d = 1,2,3; Ω = ball, cube, and every
  bounded measurable Ω of finite volume in d = 2,3; unbounded finite-volume Ω is explicitly
  NOT claimed — the frozen PoincareTest is false there, corridor counterexample D12).
- **The S18 item that stands on form B's flux closes with it**: the flux theorem is now
  independently compiled and certified at exactly the standard axiom set, on a fresh build
  with the record's lake folder off the path.
- Captures refreshed: `qwmd_build.out`, `qw5b7_build.out` (timing/RSS lines only; the axiom,
  statement, twins and anchor captures are unchanged).

Information only; adopts nothing; changes no gate word.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
