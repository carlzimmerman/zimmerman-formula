PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA12 departure D1 (POST RESULT): T6 replaced by a pointwise curve-response check

Committed ALONE, before any number from the new check is computed. The frozen `CRITERIA.md` is not edited. The frozen
word stays printed: NOT EVALUABLE (grader not trusted), with T6 failing at 1.9 %.

**Origin.** Requested through the coordinating session. The owner relayed it from Neon, an outside model. This is a
change to a trust check made AFTER that check failed.

## What changes

**Old T6 (frozen, failed).** Does the pooled grader score depend on the cross section? Test: sigma x 10 must move the
free-Upsilon pooled rms by >= 5 %. Result: 0.0968 -> 0.0986, 1.9 %, FAIL.

**New T6 (D1).** Does the compiled model curve depend on the cross section? On DS2 M-Du none, at zero scatter and at the
fixed SPARC Upsilon_disk = 0.5 (bulge 0.7):

    S = RMS over all half-A data points (the grader's OK mask at Upsilon 0.5) of
        |log10 g_pred(sigma x 10) - log10 g_pred(sigma)|,   with g_pred = g_baryon + g_halo

The check passes if S >= 0.03 dex. The other two T6 twins (c +0.3 dex, abundance +0.3 dex) are kept as frozen; they
already bite.

**Choices, fixed before computing:**
- All half-A points, not an LSB subset. Cores matter most in LSB galaxies, so an LSB-only check would be easier to pass.
  The full set is the less favourable choice and needs no new subset rule.
- Total predicted acceleration, because that is what the grader compares with data. The halo-only response would be
  larger.
- Fixed Upsilon 0.5, so the free fit cannot move the curves.
- The 0.03 dex threshold as given, not tuned.

**MUTATE twin.** The same S with sigma x 1 against itself (S = 0) must FAIL the check.

## The new check is weaker

- The new T6 can pass while the grader's score stays blind to sigma. It shows that the compiler responds to the cross
  section, not that the gate can tell cross sections apart.
- A DS word read under it means "graded by a gate whose rms barely depends on sigma for these inputs". That caveat goes
  beside every word.

## Not blind

- The old T6 twin already printed DS2 M-Du none at 0.0968 (base) / 0.0986 (x 10), above the 0.0660 line.
- Every zero-scatter DS row is known: 0.091 to 0.120 free and 0.169 to 0.312 fixed, none under 0.0660.
- PA12's post-result information (`pa12_info.out`) already showed the per-galaxy median of the median |Delta log g_total|
  at Upsilon 0.5 as 0.033 dex, with 53 % of galaxies above 0.03. So the new check's outcome was largely foreseeable;
  S is a different statistic (point-weighted rms) but close to it.
- A pass of the new T6 lets the Monte Carlo be read, but no DS row is expected to pass G*.

## Unchanged

- S1, S2, T1-T5 and their results.
- T2 per row: the DS1 rows stay NOT EVALUABLE row by row; the Monte Carlo runs only for T2-passing rows (all DS2).
- The gate G* and the words of `CRITERIA.md` section 5. Form B is graded by G* beside every row.
- Half B stays unread.
- In `RESULT.md` the old T6 result is printed beside the new one.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
