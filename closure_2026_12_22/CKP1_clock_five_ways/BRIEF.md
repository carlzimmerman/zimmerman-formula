# CKP1 working rules

- `FROZEN_CRITERIA.md` rules. Write only in `<NAME>/` and `board/<NAME>.md` of this folder. Change no other file in the repository.
- No git writes of any kind (add, commit, push, stash, checkout, fetch). The lead commits. Never search the whole repository; name folders.
- The computer is shared and busy. **Python:** at most two programs at a time in this lane. From the repository root, in one shell call: `B=$PWD/closure_2026_12_22/CKP1_clock_five_ways/board; L=; while [ -z "$L" ]; do for i in 1 2; do mkdir "$B/.py_lock$i" 2>/dev/null && L="$B/.py_lock$i" && break; done; [ -z "$L" ] && sleep 5; done; trap 'rmdir "$L"' EXIT;` then `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 python3 -B x.py`. Each program small enough for about a minute; split a longer one. Take the lock only for the run itself. **Lean:** one at a time, `board/.lean_lock` the same way, from `fable_independent_2026/lean_2026`: `nice -n 19 lake env lean -j1 <file>`; never `lake build` or `lake update`; no `sorry`; print the axioms.
- Never remove a lock you did not take. No simulations with large grids.
- Other lanes' programs may be imported or copied into your folder, never changed.
- PLAN on your board first: premises, near rows, what would refute it, before any number. Then dated lines, FOR <OTHER NAME> notes, at the end `READY FOR REVIEW: <word canonical> / <word alt>`.
- `<NAME>/RESULT.md`: at most about 80 lines. Line 1: the word per footing and one sentence. Then premises, what follows, numbers with units checked in SI, F1 to F7 one by one (or the scores), every variant tried, what is not shown, the weakest step, nearest rows. No unfilled placeholders at hand-in.
- Every deciding program has a control that must fail (exit 1), written to its own output file.
- Honesty: a failed route is a full answer. Say what was put in by hand. Do not tune after seeing the outcome; if you must repair a program, keep the first output and say so. Nothing here is evidence for form B when ordinary halos do as well.
- Web look-ups for physics papers are allowed. No names, mail addresses or project details in a query. Quote no paper at length.
- No home paths, no personal names, no chat words in any file. Plain words, short sentences, no em dashes. Say "Carl's", never "owner". Cold dark energy, never a particle.
- Final message to the lead: at most 12 lines. Word per footing, the one reason, the weakest step, files.
