# LCC7 frozen criteria: can a ripple of any size ring, settle or last?

2026-12-25, on Carl's request to prove in Lean what [RSG1](../RSG1_do_the_ripples_stop/RESULT.md) found. Committed alone with [LCC7_Statement.lean](LCC7_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

RSG1 found with two programs that ripples of push and clock round a galaxy do not stop growing. Why they cannot rests there on one quantity that can only rise, shown by computer algebra and by hand. Here that is to be proved, from the relativistic action on record to the end of the ripple. **Not blind:** I know RSG1's result and worked the proofs out by hand before writing this page.

## 2. The targets, in words

A ripple here is plane: it runs in one direction, at any angle to the push. Its size is free; nothing is taken to be small in the clock's rate N or in the slope of the push.

| | statement |
|---|---|
| S1 | where the ripple's action comes from: RFM3's whole action (as in LCC3 to LCC6) on flat space-time is gravity's part plus the part of clock and push; and for ripples ever shorter the tilt of the clock's slices drops out |
| **S2** | the equations of ripples of any size: the action allows a ripple if and only if they hold, also where the push passes its threshold |
| **S3** | the sum of theta times slope, both counted from their means, can only rise |
| **S4** | no ringing, no standing, no travelling: what is there again later, in its place, moved or mirrored, was no ripple |
| **S5** | a ripple whose quantity is above zero ends before a time that is written down, unless its slope passes every bound |
| **S6** | the only way to last for ever with bounded slopes is to die out; and a ripple that always was and always will be is none |
| S7 | the same for a ring of cells, as the programs run it: every start runs for a while, none returns, and one with the quantity above zero ends, with no condition on the slopes |

## 3. What counts

- **PROVED:** S1 to S7 as frozen, no `sorry`, only Lean's three standard axioms, the files of LCC1 to LCC3 they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** (F1) S5's "cannot last for ever" for lam = 0; (F2) the same without the quantity above zero; (F3) S7's "what returns was at rest" with lam of the other sign; (F4) the same if only the slopes return, and not theta; (F5) every start of cells not at rest ends.

## 4. Done before this page was committed

[lcc7_known.py](lcc7_known.py) holds the frozen formulas against numbers got by other routes: theta and volume from Christoffel's symbols; the clock's equation from the action itself, changed a little; the rise and its two sources; the constant in S5; runs of cells; an exact ripple of two cells. 7 of 7 pass ([output](lcc7_known.out)); with two wrong formulas put in, 3 of 7 fail ([output](lcc7_known_MUTATE.out)). This shows the statements to be likely true. It proves nothing.

## 5. What no word here says

- Not that the theory is right, and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. **This is a proof against the action on record,** not for it.
- **The metric is held flat.** How gravity answers the ripple is left out (RSG1: a part in a thousand, lam itself). That the curvature of flat space-time is none, so that gravity's part of the action does not change with the slices, is textbook and not proved here.
- **Plane ripples only,** in a stretch without charge, short against the galaxy. Round galaxies, ripples that bend, and ripples in many directions at once are not covered.
- **That smooth ripples exist is not shown** except for rest and for lam = 0. S3 to S6 say what a ripple would have to do if there is one; RSG1's runs suggest that a general start has none at all, however short. For cells existence is in S7.
- **The time in S5 is not an estimate.** For RSG1's start (0.3 a0, 1 per cent, 10 kpc) and slopes up to 0.5 a0 it is about a million times longer than what the programs show: some 23,000 years instead of days. It proves that there is an end, not when.
- S5 leaves a second way out open: a slope that passes every bound. RSG1 saw slopes of at most a few a0.
- How a ripple ends (push lets go, or N to infinity) is not proved.
- Lean checks the proofs, not the reading of RFM3's action, which was written by hand in LCC3.

Expected, written now: S1 0.9, S2 0.85, S3 0.95, S4 0.95, S5 0.95, S6 0.9, S7 0.9.

Termination line: LCC7; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
