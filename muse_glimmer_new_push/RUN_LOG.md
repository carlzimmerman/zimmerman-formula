# RUN_LOG

**This push identified; it did not run the tests.** All 23 scripts
(`s00`–`s22`) were syntax-checked only (`python3 -m py_compile`, all pass).
No script was executed, no Lean file was compiled, nothing was committed.

## To run later (in order)

```bash
for f in muse_glimmer_new_push/scripts/s*.py; do python3 -B "$f"; done
```

Expected: each prints PASS/FAIL against its own kill line. The toys are
deliberately crude — a FAIL kills the door as stated; a PASS only earns
the real lane.

## Open questions for Carl

1. Is alt-only acceptable as the working footing, or must canonical be
   rescued by a new mechanism (D1/D2)?
2. Which tier first: Tier 1 (joining field) or Tier 3 (kappa/5.41/D0)?
3. Should MG1 (maximality of the law) be proved in Lean before any new
   physics, as a cheap certified anchor?
