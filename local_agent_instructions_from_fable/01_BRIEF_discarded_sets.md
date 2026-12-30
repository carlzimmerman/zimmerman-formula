# J1: the two sets that EVP1's search is said to have discarded

Read `00_SHARED_RULES.md` first. Suggested agent: DeepSeek. Not HY and not Astra, because the
claim is theirs. Size: about an hour. It reads saved results and runs one grader; it starts
no search.

## The claim to test (not checked by the writer of this brief)

HY, in `hy_41_flash_push/FINDINGS_WHERE_WE_WENT_WRONG.md` (near lines 55 to 59) and
`hy_41_flash_push/CLOSURE.md`, and Astra, in
`astra_63_push/framework_audit_2026_12_30/README.md`, say:

* commit `c7866281c8` restarts the subset search of EVP1 and drops feasible points that
  earlier local searches had saved;
* two saved sets pass AGC 114905, the Milky Way, the dwarfs and the cosmic budget;
* they fail only part p7, by `9.6517 / 9.4958` on canonical and `8.8233 / 8.5111` on alt.

HY also says the repaired ranking gives a worst excess of `1.4786` (canonical) and `1.4422`
(alt), which would mean the worst part is still 48% and 44% over its line. The two statements
have to be reconciled: say what each pair of numbers measures.

## What the record says

`closure_2026_12_28/EVP1_every_part_at_once/` holds the grader and the searches. Part names
are in `evp1_lib.py` (`WORDS`, `LINE`). Part p7 is the light to 2.7 Mpc as printed, with a
line of 73.68 in chi-square. EVP1's verdict on record: no set passes, ours or the usual.

## Steps

1. Copy `evp1_lib.py` and the data it reads into the job folder. Do not edit the copy of the
   grader. Reproduce EVP1's own known answers first (`evp1_known.out`).
2. Find the two sets: in `evp1_search_*.json`, `evp1_second_look_*.json`, in HY's
   `waves/w1_d04/` and `scripts/door04_evp1_frontier.py`, and in `git show c7866281c8`.
   Write each set down in full, with where it was found.
3. Grade each set with the unchanged grader, on each footing, raw values on: all ten parts
   (`p1` to `p8`, `p19`, `p1b`), value, line, pass or fail, and the ratio to the line.
4. Grade ordinary gravity with counted halos (EVP1's usual set) through the same call.
5. Read the search code and say plainly whether it can discard a saved feasible point, with
   the file and line. Do not rerun the search.
6. Report the lowest p7 reached by any set on record that passes every other part.

## Kill line

If either set fails any part other than p7 under the unchanged grader, the claim is wrong as
stated. Record it and stop.

## Done looks like

One table per footing: ten parts by three columns (set 1, set 2, ordinary gravity), and one
sentence: "apart from p7, set N passes / fails ...; ordinary gravity passes / fails p7 by ...".
If the sets hold, name them in `STATUS.md` so that J2 can carry them alongside P and J.

## Not in this job

No new search, no new rule set, no change to a line, no reading of the p7 data other than as
printed. Whether the printed light data are sound is a separate question; note it, do not answer it.
