# BHS1 A11 — FROZEN CRITERIA: is A7's `VarOK` the zero class; repair on the BHS1 lane; inhabitation scan

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled. Committed alone, before any A11 Lean file, script or build.

## What is already in the record (read before this freeze)

- HIL1 (criteria 5f1ef9af0c, result origin aaad9fd41d), `HIL1_Vacuity.lean`: `HIL1.varOK_trivial` proves that every
  field of a `BHS1.A7.VarOK` variation is identically zero (the four `ContDiff ℝ ⊤` fields are the analytic level in
  the pinned Mathlib; an analytic function on R^4 that vanishes near the origin, which no compact subset of the chart
  contains, is zero), and `HIL1.hilbertIntegrated_zero` proves that A7's premise `HilbertIntegrated` then holds for
  the zero functional. HIL1 re-ran A7's matter part on a smooth class `HIL1.A7s.VarOKs` and dropped
  `HilbertIntegrated`, `stealth_stationary`, `stealth_action_stationary`.
- NVA1 (origin ec31830188): the copy `BHS1H.A7.VarOK` (A9, `BHS1/H/Stationary.lean`) is the same class
  (`NVA1.D.varOKH_trivial`); `BHS1H.A9.stationary_on_wide_domain` is about the zero variation.
- BHW1 (criteria 57a44ae807) is a separate open lane on the wide chart through FEQ1. A11 does not touch its files.

So the brief's question 1 already has a record answer: VACUOUS. A11 re-proves it on the BHS1 lane's own files and does
what HIL1 did not: repairs the BHS1 classes in place-copies that keep A7's and A8's statements (the cited premise
`HilbertIntegrated`, `stealth_stationary`, `stealth_action_stationary`) and A9's wide-domain theorem, so A6–A10 can
be read against a non-trivial class.

## Items

**V (the record's classes are the zero class).** In a new file `BHS1/R/Witness.lean`:
- V1 `old_varOK_zero`: every field of a `BHS1.A7.VarOK` variation is identically zero.
- V2 `oldH_varOK_zero`: the same for `BHS1H.A7.VarOK`.
- V3 `old_premise_zero` / `oldH_premise_zero`: `HilbertIntegrated` (each copy) holds for the zero functional and for
  the evaluation functional `fun δ => δ.G 0 0 x0` at any point x0. The second shows the old premise accepts a
  functional that is not a first variation of anything: it constrains nothing.
- The field that forces zero is named in the result (expected: the four smoothness fields `cG cT cP cl` at level ⊤,
  together with `hKD`, which keeps the support off the origin; `hK` alone does not).

**R (the weakest repair).** Repair = the four smoothness fields of `VarOK` (and the three helper lemmas with the same
level: `Jfl_contDiffOn`, `pd_smooth`, `pd_cont`) at `ContDiff ℝ ∞` (smooth) in place of `ContDiff ℝ ⊤`. Nothing else
in the structure changes. Copies, the record files not edited:
- `BHS1/R/Stationary.lean`: copy of `BHS1/Stationary.lean`, namespace `BHS1R.A7`, the level change above only.
  `HilbertIntegrated`, `stealth_stationary`, `stealth_action_stationary` kept, now quantifying over the repaired class.
- `BHS1/RH/Stationary.lean`, `BHS1/RH/Interior.lean`: copies of `BHS1/H/Stationary.lean` and `BHS1/H/Interior.lean`
  (A9, wide domain r > 0, f < 1), namespaces `BHS1RH.A7`, `BHS1RH.A9`, the same level change only.
- A script diff lists every changed line against the source file; any change beyond namespace, import, `open` and
  the level (`⊤` -> `∞`, `le_top` -> an equivalent `1 ≤ ∞` step) is a departure and is listed.
- "Weakest" is read as: the smallest change to the structure that admits a non-zero member; that A7's proofs need at
  least C^2 in the fields is stated from the proofs (`pd_smooth` is used on derivatives), not proved minimal.

**W (non-vacuity of the repaired class).** In `BHS1/R/Witness.lean`:
- W1 `varOK_nonvacuous`: if the chart domain `D6 (US M Lam)` (between the horizons) contains a point x0, there is a
  variation δ and a set K with `BHS1R.A7.VarOK M Lam δ K`, `δ.G 0 0 x0 ≠ 0`, `δ.G` symmetric, and `δ.T x0 ≠ 0`
  (metric and clock both non-zero at x0).
- W2 `varOK_nonvacuous_wide`: the same for `BHS1RH.A7.VarOK` on the wide domain; instantiated at M = 1, Lam = 0 at a
  horizon point (r = 2) and an interior point (r = 1), theta = pi/2.
- W3 `chart_point`: `D6 (US 1 0)` contains (0, 4, pi/2, 0) (so W1 has a concrete instance).
- W4 `new_premise_rejects_eval`: for s = 1, the repaired `HilbertIntegrated` does NOT hold for the evaluation
  functional of V3 (it holds for the zero functional on the hole, since Ein = 0 there; the point is that it now
  constrains the functional).
- W5 `a7r_hypotheses_inhabited` (GCW1 W1/W2 method): one explicit tuple meets every hypothesis of
  `BHS1R.A7.stealth_action_stationary` at once (s = 1, M = 1, Lam = 0, W = F = 0, a functional satisfying the
  repaired premise, the W1 variation, symmetry), so its conclusion is about a non-zero variation; the same for
  `BHS1RH.A9.stationary_on_wide_domain` with the W2 variation at the horizon point.

**S (other hypothesis structures of A5–A10).** Every `structure`, `class` or Prop-valued `def` used as a hypothesis
in `BHS1/*.lean` and `BHS1/H/*.lean` is listed (`Jet`, `Var` are data; `VarOK`, `HilbertIntegrated`,
`HilbertVariation`, `CovariantELForm`, `PalaisStaticSpherical`, `Dom`, `D6 (US ..)`, the H copies), and each
non-repaired one gets a Lean witness in `BHS1/R/Witness.lean`: S1 `hilbertVariation_inhabited` (ELgrav := its right
side), S2 `covariantELForm_inhabited` (SolvesA := True) and S2' `covariantELForm_false_fails` (with SolvesA := False it
is false on the hole, so the premise is not trivially true either), S3 `palais_inhabited`, S4 `dom_inhabited`.
A10 (`BHS1/H/Bifurcation.lean`) has only numeric hypotheses (0 < M, 2M < r); one witness instance S5 is given.
A scan of the source text (script) reports every `ContDiff ℝ ⊤`, `AnalyticOn*`, `ω` in `BHS1/` and lists any other
hypothesis-shaped definition it finds; an unlisted one is reported, not hidden.

**MUTATE.** `BHS1_A11_MUTATE.lean`: (M1) W1's statement with the record's `BHS1.A7.VarOK` and W1's proof; (M2) W4 for
the old premise. Both must fail to compile (exit != 0).

## Checks

- From-scratch build of the new modules (oleans of `BHS1/R`, `BHS1/RH` removed first); exit 0; time and peak RSS
  (<= 6 GB) recorded.
- `BHS1_A11_Axioms.lean`: `#print axioms` of every A11 theorem and of the repaired main theorems; only
  `[propext, Classical.choice, Quot.sound]`; zero `sorry`.
- MUTATE exit != 0, both errors at the mutated statements.
- lakefile.toml re-read before any edit; expected: no edit needed (`BHS1.R.*`, `BHS1.RH.*` sit under the `BHS1` root).
  It is not committed.

## Words

- **VarOK NON-VACUOUS (witness)**: V1/V2 fail to prove and a witness exists for the record's class.
- **VACUOUS, REPAIRED**: V1–V3 proved, R compiles with the listed level change only, W1–W5 proved. Suffix: S18
  results HOLD (every A7/A8/A9 statement compiles unchanged on the repaired class) or WEAKEN (which, and how).
- **VACUOUS, NOT REPAIRED**: V proved, R or W not achieved; the result states what BHN1 overstates.

## Deliverables

`RESULT_A11.md`; `BHS1_A11_S18_PATCH.md` for DRV1 (not applied); if BHN1 overstates anything, a plain erratum
paragraph drafted in `RESULT_A11.md` and nothing published (a Zenodo version needs Carl's go in the lead chat). BHN1
kit files not touched; BHS1/*.lean and BHS1/H/*.lean not edited. Limits: one chart each, off the axis, r > 0; r = 0,
the axis and the bifurcation sphere excluded; no claim about stability.
