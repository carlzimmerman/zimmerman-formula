# J2: small satellites, then mergers, under the rule of LTF1 exactly as frozen

Read `00_SHARED_RULES.md` first. Suggested agent: Ergo. Size: days. This is the job that
decides whether sets P and J carry bodies in motion.

## Where the record stands

* `closure_2026_12_29/LTF1_the_final_check/`: `RULES.md`, `FROZEN_CRITERIA.md`, `RESULT.md`,
  `PLAN.md`. Sets P and J passed cleanly on alt: galaxies inside clusters keep their inner
  mass. It was no win, because ordinary halos do the same.
* `closure_2026_12_29/LTS3_a_bit_belongs_to_the_halo_that_holds_it/`: the fourth and last
  version of the membership rule, and `FINAL_CHECK_DECISION.md`: both sets go on, with no rule
  changed, to small satellites and then to mergers, each with a page of its own before any run.
* This is the fourth version of the rule, and one known answer was asked twice. Say so in the
  title of the new page, with the count.

## Step 0: two faults reported in the programs, to settle before anything else

Work on copies. Never edit the record.

a. **A cap of 60 passes.** `range(60)` stands at
   `closure_2026_12_29/LTS3_a_bit_belongs_to_the_halo_that_holds_it/lts3.py:8` and at
   `closure_2026_12_29/LTF1_the_final_check/second_check.py:128` (the cap was seen by the
   writer of this brief). Find out whether any graded run reached pass 60 without settling.
   If one did, run to convergence with a stated tolerance.

b. **A threshold applied to terms instead of the sum.** HY and Astra say rule M2 of
   `closure_2026_12_28/LTS2_a_halo_joins_only_where_it_is_slow/` (commit `2a7d82f1d6`) tests
   each term where the written rule tests the sum, and that LTS3 inherited it. Not checked by
   the writer of this brief. Compare the program with the words of `RULES.md`. The written
   rule is the rule: a program that departs from it is mended, the rule is not.

c. If either mend changes the program, rerun LTF1's known answers and its two graded sets with
   the mended copy. **If LTF1's grade changes, stop and report before going on.** That result
   matters more than the satellites.

Also in step 0: `ergo_1_push/wave2/WAVE2_STATUS.md` opens with a quoted chat instruction and
the word "Owner". Reword that line (rule 4 of the shared rules) in a new commit.

## Step 1: the page for small satellites, frozen before any run

* The question in one sentence, and the count of earlier askings.
* The bodies: which satellites, from which simulation or catalogue, with every cut.
* The rule: `RULES.md` of LTF1, word for word, by reference to its sha256. Nothing added.
* The sets: P and J as in LTF1, on the footing LTF1 used, plus any set J1 confirms.
* The pass line and a control that could have failed.
* Ordinary gravity with counted halos through the same program.
* The kill line below.
* Commit the page with a neutral message. Then mark J2 `frozen` in `STATUS.md` with the commit
  id. From that moment J2B may start, and no later commit message of yours carries a verdict
  word or a number until J2B is graded.

## Step 2: run and grade

Known answers, then the graded runs, then at least three sabotage runs with their own output
names. Recompute the headline numbers once in SI by a separate script.

## Step 3: mergers

Only after the satellites are graded by both programs, and with a page of its own, frozen the
same way.

## Kill line

If the satellites fail under the frozen rule in this program and in J2B's, sets P and J are
closed for bodies in motion. No fifth version of the rule is written. The same holds for the
mergers.

## Done looks like

`RESULT.md` with one verdict line per set and footing, the ordinary-gravity control beside
each, and a plain sentence on whether a pass is a win or is shared with ordinary gravity.
