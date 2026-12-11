# DRV1 addendum A17: frozen criteria (BHS1 A6 on S18; FDP1 A1 beside)

Carl's decision (2026-12-10). Written and committed alone, before any check or edit of A17. Information only: adopts
nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay FITTED. The criteria of A9, A14, A15 and A16 are
frozen and not edited. No new word: reading 1 uses A9's words; reading 2 uses A14's disclosed word exactly as A14
froze it, with A16's condition as A16 wrote it.

Disclosed, read before freezing:
- `BHS1_A6_S18_PATCH.md`.
- `BHS1/Variations.lean`: the header; the definitions `ELg`, `ELT`, `ELP`, `ELlam`, `HilbertVariation`, `SolvesA`;
  the statement of `stealth_solves_A_hilbert`.
- BHS1's D41 text and RESULT_A6's D41 paragraph.
- A grep of the A6 files, `Variations.lean` and `Covariant.lean` for a bibliographic citation of Hilbert's variation
  (author, year, theorem or equation number). None was found.

Not yet run: no axiom check, no sorry count, no reading of the MUTATE output.

Hash note: BHS1 A6's criteria are 8520736bfc (message). BHS1's result commit cites a8a2100725, a same-subject criteria
commit. Both are recorded. The result is 292df73232.

## What A16 froze, restated

- A14's word requires all of these:
  - every step in Lean with standard axioms, except one literature theorem;
  - that theorem named with author, year and theorem number;
  - carried as an explicit `Prop`;
  - its structure conditions proved.

  A premise that also contains a CAS step, or any other unproved step, does not qualify.
- A16's route to the word was to prove the mu_K and P variations in Lean, "so Hilbert's theorem would remain alone".
  The condition is therefore met only if, after A6, Hilbert's theorem is the only step outside Lean and it is named as
  A14 requires.

## 1. Check

- `#print axioms` here on:
  - `BHS1.A6.stealth_solves_A_hilbert`, `ELg_value`, `ELT_zero`, `ELP_zero`, `ELlam_zero`, `div_identity`;
  - `det_line`, `Sg_line`, `mu_metric_var`, `mu_clock_var`;
  - `var_G`, `var_dG`, `var_T1`, `var_T2`, `var_P`, `var_dP`, `var_lam`;
  - `W_abs`.
- Confirm `BHS1/Variations.lean` has 0 sorry and no axiom, and that `HilbertVariation` is a `def ... : Prop` entering
  only as a hypothesis.
- Confirm BHS1's Lean MUTATE output records a failure.
- Peak RSS cap: 6 GB. A check that cannot run under the cap is a departure, and nothing is upgraded on it.
- If any check fails, S18's text is unchanged.

## 2. Does D41 count as a second premise? (rule frozen here)

S18's statement is that the hole solves action (A): the action is stationary under compactly supported variations.
A6's `SolvesA` is defined as the vanishing of the EL operators E - d_c E_c + d_a d_b E_ab built from Lean
derivatives. The step from "these operators vanish" to "the action is stationary" is D41: integration by parts plus
the fundamental lemma, i.e. the Euler-Lagrange theorem for a second-order density. It is not proved in Lean.

Rule:
- D41 is part of what S18 asserts, not a definition outside it. A16 graded the EL identification itself
  (`CovariantELForm`) as the premise, and D41 is the part of that identification A6 leaves outside Lean.
- So D41 counts as a second unproved step, unless one of these holds:
  - (i) it is proved in Lean;
  - (ii) it is itself the content of the single named literature theorem carried as a `Prop`.
- Here it is neither. `HilbertVariation` states only the gravitational EL value, and D41 is carried inside a
  definition (`SolvesA`), not as a named `Prop`.

Expected answer: **D41 counts as a second premise.**

## 3. Readings

- **Reading 1 (A9's words; the row word).** A premise carried as a hypothesis is not PROVED, so **S18 stays OPEN**.
  If the check passes, the reason narrows. Lean proves every matter variation (mu_K at any jet; P sector, clock,
  lambda at P = 0) and the vanishing of the matter EL operators on the chart. The steps outside Lean become:
  - (a) Hilbert's variation (`HilbertVariation`);
  - (b) D41, the Euler-Lagrange theorem linking the operators to stationarity.
- **Reading 2 (A14's word).** The word applies only if both of these hold:
  - D41 does not count (section 2);
  - `HilbertVariation` carries the naming A14 requires (author, year, theorem or numbered-equation locator in the file).

  Expected: **the word does NOT apply**, for two independent reasons:
  - D41 is a second unproved step;
  - no bibliographic locator for Hilbert's variation is in the file.

  Reading 2 then reads: "the 4-D equations and all matter variations PROVED on the chart; outside Lean: Hilbert's
  variation and the Euler-Lagrange integration-by-parts theorem (both classical)".
- **Route to the word, recorded, not graded.** Two steps:
  - name Hilbert's variation with a precise locator;
  - either prove D41 in Lean on the chart (a finite integration by parts over compactly supported test variations),
    or fold D41 and Hilbert into one cited classical statement.

## 4. Beside, no count change

FDP1 A1 (6f9eac78fa): in Lean, a_c - g = S_x exactly, and TRANSFER FORBIDDEN extends to any W, with m uniform in
space. Recorded with its hash; not re-run, not graded.

## Hygiene

- No edits to BHS1 or FDP1 files; no lakefile edit.
- Explicit-path commits and lane-limited replay.
- Peak RSS <= 6 GB, LEAN_NUM_THREADS=2.
- No quotes of Carl's words. Verdict first.
- Counts expected unchanged:
  - 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS, 2 POSTULATE, 1 FITTED, 3 OPEN, plus S18 OPEN;
  - SPINE CLOSED NO, SPINE COMPLETE NO.
