# GTR1 addendum 2: the second full run, and the one check it failed

2 January 2027. Written and committed before check K4 is rerun. **Information only; adopts nothing; moves no gate word.**

## What the second full run gave (gtr1.out, gtr1_runs.json, committed with this page)

- **NOT EVALUABLE on both pulls**: 7 of 9 checks pass. K4 fails on both: with no winds and no cooling there is no hot gas inside at all (0 K against a virial 5.5e5 K).
- Many runs are not finite: at eps = 1 nearly every one, and some rows at eps 0.2 and above. GTR1's page has no rule for these. Its word function counts them as not passing, because comparisons with nan are false. They are listed in RESULT.md.
- What it showed all the same: the outcomes are two-sided, as in the first run. Weak winds keep almost everything inside. Once the winds win, the gas goes out and the galaxy is left starved: 14e9 to 20e9 in stars, no hot gas. No run at X = 11.9 leaves a Milky Way with its corona.

## Why K4 failed

The galaxy's wall took every zone that reached it while colder than 3e4 K. In-falling gas that had not yet been shocked was therefore swallowed on arrival. Nothing piled up at the wall, so no shock formed and no halo was heated. This is an artefact of the program, not of the physics. Gas can settle onto a galaxy only by radiating away the energy of its fall. With cooling off it cannot.

## The change (gtr1_core.py, one condition)

The wall now takes gas below 3e4 K only when the cooling function is not zero ("the gas can radiate"). Every graded run has cooling on, so none of them changes. The rerun shows this for one of them, which must come out bit for bit the same. Only K4, which turns cooling off, is affected.

## What is rerun

Only K4 on both pulls, plus the graded run P1, eps = 0.1 as the identity check (gtr1_addendum2.py, writing gtr1_addendum2.out). A scratch test of the same change was seen before this page was written: hot gas at 0.69 (P1) and 1.37 (P2) of the virial temperature.

## The word after the rerun

If K4 then passes on both pulls and the identity holds, the graded words of the second run stand as printed in its tables. P1: IT DOES NOT GO OUT. P2: IT DOES NOT GO OUT. Rows: see gtr1.out. Those words come from a run that was NOT EVALUABLE when it was made; this page says so, and RESULT.md will too.

GTR1 addendum 2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
