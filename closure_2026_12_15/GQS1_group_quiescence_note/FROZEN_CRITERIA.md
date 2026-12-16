# GQS1: note on the satellite-quiescence lead in DESI DR1 groups (frozen criteria)

Committed alone, before the facts script, the note or any certificate in this folder.

## What the note is

A short working paper reporting the record's pre-registered lanes QW18-QW29 on the DESI DR1 BGS group
catalogue v1.0: under form B (sigma_los^4 = (4/81) G M_b a0, stars only) groups with more quiescent
satellites have larger velocity dispersion at fixed stellar mass, and a one-parameter second-argument form,
fitted on half of the sky, validates on the other half (QW29, criteria 259cc46ea3, word FORM-REPLICATES on
both footings). It is a report of committed results; no new fit is run here.

## Rules

R1. Every number in the note comes from a committed result file of QW18-QW29, read by GQS1_facts.py into
    GQS1_facts.json. The audit (GQS1_audit.py) checks that each numeric fact quoted in the TeX matches
    GQS1_facts.json at the printed precision. Any unmatched number fails the audit.
R2. Each lane is quoted with its own frozen word. The note states the lane count, the four controls that failed
    to absorb the effect, the three readings still standing, and that this is not a gate row.
R3. Both footings are reported; where the numbers are identical (the regression residual depends on a0 only
    through a constant shift absorbed by the intercept) the note says so, and never pools them.
R4. Lean certificate (GQS1.lean): the arithmetic comparisons the note states (each half's z >= 5, |z_diff| < 2,
    |z_hold| < 2, K1 counts, 10^(4 beta) per SD within the stated range), every number marked with its fact id;
    the every-theorem-negated twin must fail to compile.
R5. Words: READY (audit passes, Lean compiles, twin fails, PDF builds); otherwise NOT-READY with the failing item.

## Status lines

Information only. Not a gate row: the board is unchanged. kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
