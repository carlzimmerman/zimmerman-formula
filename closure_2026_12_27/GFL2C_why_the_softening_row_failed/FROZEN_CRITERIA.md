# GFL2C frozen criteria: why did the softening row of GFL2B fail?

2026-12-27. Committed alone, before any program or run of this lane. **After the fact and not blind:** the session that writes this has read GFL2, GFL2B and its rows. Cold dark energy, never a particle. kappa = 1/2 and 5.41 FITTED. Footings never pooled.

## What is asked

[GFL2B](../../closure_2026_12_24/GFL2B_blind_galaxy_from_lumps/RESULT_BLIND.md) is FRAGILE on both footings. Its row (d), softening 3 kpc in place of 1.5, ends +0.39 (canonical) and +0.66 dex (alt) too heavy, with thousands of breakings. Is that a fault of the program at this softening, or a second way for such a galaxy to end?

**Nothing found here takes the word FRAGILE away.** The page of GFL2 gives it when a row turns, and one did.

## What was seen before this page was written

- In both failed runs the breaking starts in one and the same common step, the one that ends at 1.848 Gyr. This is the first step after the threshold falls under 0.4 (1.804 Gyr: 0.400; 1.848: 0.391). There the program changes what it holds between two solutions of the field equation: before, the field equation's part of the flux; after, its part of the push (`EARLY = .4` in `lib.py`, set by hand when known answer (e) was mended).
- In that step what the field equation adds goes from 0.47 and 0.40 of the push to 7.9 and 14.6 of it. In the six votes, the four other rows with the field equation and the two round starts it stays at 0.75 or less there.
- Known answers were made at 1.5 kpc only.

So the switch is suspected. This lane tests it.

## Runs

GFL2B's program as committed, called from outside with one number changed (`EARLY`), start 1008, same seeds of the draws. No file of GFL2B is changed; runs go to `_external_data/gfl2c/`.

| | softening | what is held | draw | until | footings |
|---|---|---|---|---|---|
| **C1** round start (known answer (e)) | 3 kpc | as committed | 1 | today | both |
| **C2** round start | 3 kpc | flux at all times (`EARLY = 0`) | 1 | today | both |
| **B** | 3 kpc | as committed | 2 | 3 Gyr | both |
| **A** | 3 kpc | flux at all times | 1 | today | both |
| **D** the vote again | 1.5 kpc | flux at all times | 1 | today | both |

Up to the switch A is the same run as row (d).

## Words, a footing at a time

d and "on the law" as on GFL2's page (|d| <= 0.10 at every voting radius, mean of the last 1 Gyr).

- **THE SWITCH DID IT:** A is on the law and has fewer than 2,000 breakings; and C2 gives GWP14's galaxy back by the line of known answer (e) (0.06 up to R/2, 0.10 at R); and B breaks at least 2,000 by 3 Gyr, so that the failure is not one draw's chance.
- **NOT THE SWITCH:** C2 passes, and A is off the law.
- **CANNOT TELL:** anything else.

Beside, no part of the word:

- C1 says whether the program as committed can do the round galaxy at 3 kpc at all.
- **D asks whether the vote itself hangs on the switch.** If D is off the law on a footing, this is said on GFL2B's page as a second mark against its first start, as plainly as a row.

## What it may say

THE SWITCH DID IT: row (d) turned through a setting of the program, and with that setting out of the way the first galaxy settles at 3 kpc too. FRAGILE stays, with this beside it. NOT THE SWITCH: the outcome hangs on the softening for a reason not yet known, and the galaxy grown from lumps is less sure than the vote made it look. Neither is evidence for the form over ordinary halos in nature.

## Expected, written now

THE SWITCH DID IT 0.60 on each footing; NOT THE SWITCH 0.20; CANNOT TELL 0.20. D on the law 0.85.

Information only; adopts nothing; moves no gate word.
