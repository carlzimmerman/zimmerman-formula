# DR4HIS1 FROZEN CRITERIA: every prediction ever made for Gaia DR4, tested on today's data where they allow it

Written 2026-12-02 at about 17:30 UTC and committed alone, before any code of this lane exists and before any
wide-binary catalogue, fit or label exists on DR4. Governing decision:
`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02g_DR4_TEST_EVERY_PREDICTION.md`.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. Scope and what is untouched

The 75 rows of `closure_2026_12_02/DR4TL1_master_task_list/tasks.json` (inventories beside it), plus any DR4 statement
of the outcome-complete registration DR4OC1 (v1.0 to v1.2) and of the pre-data record DR4REC1 not already a row. The
headline rows of the adopted theory are scored by the release-day chain and are not rescored here. No frozen file is
edited; no registered label of the adopted theory is produced, changed or commented on by this lane.

## 1. For every row, one of four classes, decided from the seal's own text

- **A. SCORED AS SEALED (HISTORY).** The seal states a number or band and a rule (a kill line, an exclusion
  threshold, a label rule), and a DR4 product the record already has, or will have from the registered chain, gives
  the quantity as the seal defines it. The row is scored by that rule exactly, per footing where the seal has
  footings, and its own label word is printed. Heading on every such line: "HISTORY: scored for the version that
  sealed it; no weight for the adopted theory".
- **B. COMPARED, NO LABEL.** The seal states a number or band but no rule, or its rule needs an error model it does not
  give. The measured quantity is printed beside the predicted one with the difference in units of the measured error.
  No label word.
- **C. NOT TESTABLE AS SEALED WITH TODAY'S DATA.** The quantity needs a product the record does not have (a vertical
  catalogue, a third-party analysis, a longer baseline, a different instrument) or a method the seal does not fix.
  The lane says what would be needed, whether ESA's DR4 holds the raw material, and the size of the work. It does not
  build the method.
- **D. NOT A GAIA DR4 QUANTITY**, or not a registration by its own record. Said in one sentence.

## 2. Rules for the scoring itself

1. The inputs are the release-day products as they are: the self-built curve and its measurement file
   (`release_2026_12_02/milky_way/frozen/`), and, when they exist, the primary catalogue, the pipeline's fit lines,
   the separation bins, the R results. Read-only. Where a seal's quantity can be computed from the primary catalogue
   by a statistic the seal defines (a binned velocity ratio, a split by orientation), it is computed by code written
   here, with the seal's definition quoted beside it.
2. A seal's rule is applied with the seal's own numbers, thresholds and error treatment. If the seal's error
   treatment cannot be reproduced, the row is class B.
3. Both directions are reported the same way: a retired prediction that the data fit, and one that they contradict.
   Neither is carried over to the adopted theory.
4. "Self-built only" stands beside every Milky Way line that rests on the record's own curve. The transport sentence
   stands beside any line resting on a bulk-derived file.
5. Wide-binary rows are prepared and rehearsed on the DR3 catalogue (NON-SCORING, code path only) and run on DR4 only
   when the registered primary catalogue exists. Nothing in this lane runs a fit of the frozen pipeline on DR4 or
   touches the once-only R run.

## 3. Checks

- **H1** every one of the 75 rows appears exactly once with its class and the sentence of the seal that decides the
  class (file and line).
- **H2** for every class A row, the scored label is reproduced by a second, independent evaluation of the rule from
  the seal's text (the lead's or a twin script's).
- **H3** on the DR3 rehearsal every wide-binary class A and B scorer runs to the end and prints its line.
- **Twin.** One class A rule with its inequality reversed: H2 must fail.

## 4. Words

Per row: its class, then for class A the seal's own label, for class B the two numbers and the distance. For the
lane: **HISTORY SWEEP COMPLETE** (H1 to H3 pass, twin bites) with counts per class, or **INCOMPLETE: <rows>**.
