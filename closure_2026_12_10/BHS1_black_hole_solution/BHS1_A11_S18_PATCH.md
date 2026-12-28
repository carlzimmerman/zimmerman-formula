# BHS1 A11 — patch for DRV1 row S18 (NOT APPLIED; DRV1 owns its spine)

> **27 December 2026, addendum A26 of the spine:** row S18 was graded again and stays OPEN, now only for a sentence on light rays. The new text cites OPR2 in place of the theorems named below, so the changes to those citations are no longer needed. The row's text in `SPINE.md` is the one that counts.
>
> **27 December 2026, addendum A27 of the spine:** row S18 was graded once more and stays OPEN. What light does around the hole is proved in Lean now, but the graded sentence had a clause on clocks that is false at one corner. The row's text in `SPINE.md` is the one that counts.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.

Source: `RESULT_A11.md` (word: VACUOUS, REPAIRED — S18 results HOLD).

1. Row S18 (chart), Lean evidence. Replace the citation of `BHS1.A7.stealth_action_stationary` with
   `BHS1R.A7.stealth_action_stationary` (`BHS1/R/Stationary.lean`, the class at `ContDiff ℝ ∞`). Add:
   *the record's `BHS1.A7.VarOK` was the zero class (`BHS1.A11.old_varOK_zero`; first `HIL1.varOK_trivial`); the
   repaired class is inhabited (`BHS1.A11.varOK_nonvacuous`) and the main theorem's hypotheses are jointly met by a
   non-zero variation (`BHS1.A11.a7r_hypotheses_inhabited`).*
2. Row S18, cited premise. Add: *as a Lean statement, the record's `HilbertIntegrated` accepted any functional
   (`BHS1.A11.old_premise_zero`); the repaired one rejects a point evaluation (`BHS1.A11.new_premise_rejects_eval`).*
   The locator (Carroll gr-qc/9712019v1 (4.66)) is unchanged. HIL1 proves the premise on the chart.
3. Row S18-H (A9, wide domain). Replace `BHS1H.A9.stationary_on_wide_domain` with
   `BHS1RH.A9.stationary_on_wide_domain`, plus `BHS1.A11.a9r_hypotheses_inhabited` (a witness at the horizon point).
   BHW1's `wide_total_stationary` is the cited-premise-free version.
4. A22 checklist, item "VarOK may be the zero class": mark it closed. It was verified (HIL1, NVA1, A11 V1/V2) and
   repaired (A11 R, W). The word of S18 does not change on this account.
5. Standing non-vacuity check (with NVA1's patch): every hypothesis class of a spine row has a Lean witness. For
   A4–A10 these are `BHS1.A11.hilbertVariation_inhabited`, `covariantELForm_inhabited`, `palais_inhabited`,
   `dom_inhabited`, `a10_instance` and the H copies.
