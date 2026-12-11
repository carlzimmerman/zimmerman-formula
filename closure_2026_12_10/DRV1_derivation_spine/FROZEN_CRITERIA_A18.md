# DRV1 addendum A18: frozen criteria (BHS1 A7 on S18)

Carl's decision (2026-12-10). Written and committed alone, before any check or edit of A18. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. The criteria of A9, A14 to A17 are frozen
and not edited. No new word: reading 1 uses A9's words; reading 2 uses A14's disclosed word exactly as A14 froze it,
with the naming condition as A17 restated it.

Disclosed, read before freezing:
- `BHS1_A7_S18_PATCH.md`; BHS1's D45 and D46 text.
- In `BHS1/Stationary.lean`: the statements of `Var`, `kj`, `Dfv`, `VarOK`, `HilbertIntegrated`, `stealth_stationary`
  and `stealth_action_stationary`, and the docstring of `HilbertIntegrated`.
- The definition of `BHS1.A5.US`: 0 < r, 0 < f < 1.
- The tail of BHS1's Lean MUTATE output.
- A sorry grep and an axiom-declaration grep of `Stationary.lean`.

No `#print axioms` has been run.

Hash note: BHS1 A7's criteria are 56ccf09764 (message). BHS1's result commit cites 3792fd83ae; the criteria file is
byte-identical in both. The result is 9d2536d1cd.

## 1. Check

`#print axioms` here on `BHS1.A7`'s:
- `first_var_line`, `chart_identity`, `div_integral_zero`;
- `matter_first_variation_zero`, `action_hasDeriv`;
- `stealth_stationary`, `stealth_action_stationary`.

Confirm also:
- `BHS1/Stationary.lean` has 0 sorry and no axiom;
- `HilbertIntegrated` is a `def ... : Prop` entering only as a hypothesis;
- `VarOK` is an admissibility condition on the variation (smoothness and compact support inside the chart domain),
  not a premise about (A);
- the Lean MUTATE fails.

Peak RSS cap: 6 GB. A check that cannot run under the cap is a departure, and nothing is upgraded on it.

## 2. Premise count (rule frozen here)

S18 earns A14's word only if, after A7, the steps outside Lean consist of exactly one cited classical statement.

D41 counts as discharged if Lean proves both of these for every admissible compactly supported variation of all of
(A)'s fields:
- the matter action's first variation, with the interchange of d/d eps and the integral;
- that this first variation vanishes on the hole.

Then the only statement outside Lean is `HilbertIntegrated` (Hilbert's integrated variation, boundary term included).
That is one classical statement.

`VarOK`, and the inputs W, F (continuous, W(0) = W'(0) = F(0) = 0), are hypotheses on inputs, not premises.

Expected: **premise condition MET**, if the check passes.

## 3. Locator condition (rule frozen here)

- A14 froze "named with author, year and theorem number"; A17 restated it as "a theorem or numbered-equation locator".
- A section- or appendix-level locator (Wald App. E.1, Carroll sec. 4.3, Landau-Lifshitz sec. 95) and a page range
  for Hilbert 1915 are neither a theorem number nor an equation number.
- A16 refused Necas 1967 "ch. 1" on the same ground. Consistency requires the same answer here, however specific the
  section.

Expected: **locator condition NOT MET**. This is the only remaining blocker if section 2 is met.

Route, recorded, not graded: quote one theorem or equation number for the integrated Hilbert variation from a copy
actually read, as BHS1's D45 already notes.

## 4. Scope (recorded, does not block)

- The chart domain is D6(US): r > 0, 0 < f < 1, sin theta > 0. That is the static region between the hole's horizon
  and the cosmological horizon, away from the polar axis.
- Stationarity is therefore certified under variations supported there. The horizon and the interior are outside the
  certified domain.
- This is recorded in S18's row as scope, as A13 recorded box scope.

## 5. Readings

- **Reading 1 (A9's words; the row word).** A cited theorem carried as a hypothesis is not PROVED under A9, so
  **S18 stays OPEN**. If the check passes, the reason becomes: one cited classical statement,
  `HilbertIntegrated`, with D41 proved in Lean.
- **Reading 2 (A14's word).** The word applies if and only if both section 2 and section 3 are met.
  - Expected: **the word does NOT apply**, on the locator condition alone. The substance is met: one cited classical
    statement, everything else in Lean.
  - If it did apply, it would apply to the sub-statement "S18 on D6(US)" outside the counts, as A14 did for S2b-box.
    It would never be in the counts.

## Hygiene

- No edits to BHS1 files; no lakefile edit.
- Explicit-path commits and lane-limited replay.
- Peak RSS <= 6 GB, LEAN_NUM_THREADS=2.
- No quotes of Carl's words. Verdict first.
- Counts expected unchanged:
  - 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS, 2 POSTULATE, 1 FITTED, 3 OPEN, plus S18 OPEN;
  - SPINE CLOSED NO, SPINE COMPLETE NO.
