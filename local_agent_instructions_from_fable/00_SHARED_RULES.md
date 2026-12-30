# Shared rules for every job in this folder

Read this before the brief. Where a brief and this page disagree, this page wins.

## Standing statements

1. Every result page opens with: **Information only; adopts nothing; no gate word moves;
   kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.**
2. Two footings, canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2). Run both
   unless the brief names one. Never average or pool them.
3. The name is cold dark energy. It is a gravitating field, never a particle, and never
   "cold dark matter".
4. Write "Carl's", never "owner". Never quote words from a chat in a file or a commit message.

## Method

5. **Freeze before running.** `FROZEN_CRITERIA.md` holds the question, the data, the cuts, the
   pass line, the kill line and the number of times this question has been asked before.
   Commit it, with its sha256 beside it, before any graded outcome exists. The commit message
   is neutral: no verdict word and no number.
6. **No change after an outcome.** A departure goes in `DEPARTURES.md` with the reason. A
   criterion changed after a result is seen makes the result NOT EVALUABLE.
7. **Known answers first.** The program must reproduce a case whose answer is known before it
   grades anything.
8. **Sabotage runs.** At least three runs with a deliberate fault must be refused. A sabotage
   run writes to its own output file, with a name that differs by more than letter case (this
   disk does not tell `x_mutate.out` from `X_MUTATE.out`). No verdict is typed into a script.
9. **Like for like.** Ordinary gravity with counted halos goes through the same program, same
   data, same line. A pass that ordinary gravity also earns is reported as no win.
10. **A fail is checked as hard as a win.** Red-team the assumptions of the data as well as ours.
11. **No agent checks its own claim.** The agent that made a claim may not be the one to confirm it.
12. Every headline number is recomputed once by a separate short script in SI units.
13. Lean: no `sorry`, standard axioms only, the checker run. Note that `ContDiff ℝ ⊤` means
    analytic; smooth is `∞`.

## The record is read-only

14. Never edit, rerun in place or overwrite a file under `closure_*/`. Copy what is needed into
    the folder of the job and work there.
15. Work in `<your agent folder>/fable_jobs/<job id>_<short words>/`. Before choosing a lane
    id, run `ls -d closure_*/<ID>*` and `git log --oneline --grep=<ID>` to see it is free.
16. Nothing lives under `/tmp` or `/private/tmp`: a restart wipes it.

## Git

17. Commit with explicit paths only: `git commit -m "..." -- <paths>`. Never `git add -A`,
    `git add .` or `git commit -a`. Several agents share one index.
18. Never rewrite history: no amend, rebase, reset or force. A mistake is fixed by a new commit.
19. Never push, pull or rebase. The public push is made from Carl's Claude session.
20. If `.git/index.lock` exists, wait and retry. Never delete it.
21. Nothing over 1 MB goes into git: no `.npz`, `.olean`, build folders or dumps. Add them to
    a `.gitignore` in the job folder.

## No personal strings

22. No home path, user name or mail address in any tracked file or commit message. Thirty-four
    files had to be cleaned on 30 December before they could be published.
    * A script finds the repository from its own place:
      `HERE = os.path.dirname(os.path.abspath(__file__))`.
    * A script prints paths relative to the repository root, never absolute ones.
    * Before each commit: `git grep -n -I -E "/Users/|/home/" -- <job folder>` must print nothing.

## The machine

23. Never `pkill` or `killall`. Stop only a process you started, by its own id.
24. Before a large run, look at free memory and free disk. One heavy job at a time. Ask before
    a download over 1 GB.

## Reporting

25. `RESULT.md` opens with one verdict line, then: what was run, what was not run, the limits,
    and which numbers were recomputed separately.
26. Mark the job in `STATUS.md` when it is claimed, when its criteria are frozen and when it is
    graded. Edit only your own row and commit only that file.
27. If a kill line is met, stop. Write it down. Do not write a rescue.
