# LCC7 result: a ripple of any size cannot ring, stand still or travel, and one that rises ends, proved in Lean

2026-12-25. **Word: PROVED.** S1 to S7 hold exactly as [frozen](LCC7_Statement.lean) in 1c82b3c622, before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps > 0, so for both footings alike, never pooled. No data were read.

**This is a proof against the action on record, not for it.** *(On record until that afternoon: since then [STA1](../STA1_a_push_that_redshifts/RESULT.md)'s action is, where the sign that drives this is turned round. The proof is about RFM3's; for STA1's that ripples stay bounded by their energy, with gravity and matter held still, is proved in [LCC9](../LCC9_ripples_of_the_action_on_record/RESULT.md).)*

**In plain words:** [RSG1](../RSG1_do_the_ripples_stop/RESULT.md) found with two programs that ripples of push and clock round a galaxy do not stop growing, and gave a reason: one quantity can only rise. That reason is now a proof, with nothing in the clock's rate or the slope of the push taken to be small. A ripple that comes back would have to bring the quantity back, and it cannot. So there is no ringing, no standing and no travelling wave of any size. Once the quantity is above zero, the ripple ends before a time that is written down, unless its slope passes every bound.

**What "ripple" means here:** plane, repeating after some length, smooth, with the push pulling along it everywhere, and short against the galaxy. S2 to S7 are about the action in the limit of short ripples, where the tilt of the clock's slices is left out.

## What is proved

| | in words | file |
|---|---|---|
| S1 | RFM3's action on flat space-time is gravity's part plus the part of clock and push, exactly; for ripples ever shorter the tilt of the slices drops out of its changes | [First](LCC7_First.lean) |
| **S2** | **the equations of plane ripples of any size:** the action, varied by clock, potential and flux, allows a ripple if and only if they hold. The push may pass its threshold, where its slope has a kink | [Equations](LCC7_Equations.lean) |
| **S3** | **the sum of theta times slope, both counted from their means, never falls;** its rate is two sums, neither ever negative | [Rise](LCC7_Rise.lean) |
| **S4** | **what is there again later, in its place, moved or mirrored, was no ripple:** all was even from the first time to the second | [Last](LCC7_Last.lean) |
| **S5** | with the quantity above zero a ripple ends before a time that is written down, unless its slope passes every bound. To stop being smooth counts as an end | [Last](LCC7_Last.lean) |
| S6 | with bounded slopes: if it lasts for ever, the quantity stays at or below zero and comes to zero, and so does all that still drives it, summed over later time; if it always was and always will be, there is no ripple | [Last](LCC7_Last.lean) |
| S7 | for a ring of any number of cells, as RSG1's programs run it: every start runs for a while; what returns in its place was at rest; with the quantity above zero it ends, with no condition on the slopes | [Cells](LCC7_Cells.lean) |

**Added after the proofs, not frozen** ([More](LCC7_More.lean)), because an independent reader found the words wider than the text:

- the quantity rises strictly, or all is even and stays so;
- cells cannot come back moved or mirrored either;
- where no flux runs along the ripple, straight across the push, the equations allow no ripple.

**Five altered statements are proved false** ([Alter](LCC7_Alter.lean), [False](LCC7_False.lean)), each by an exact solution:

- with lam = 0 a ripple with the quantity above zero can last for ever: the push stands still over a clock that runs uneven;
- without the quantity above zero the end does not follow: rest lasts;
- with lam of the other sign two cells ring for ever;
- if only the slopes return, and not theta, there can be a ripple;
- not every start of cells ends: two cells can die out. RSG1's "the smallest touch throws it off" is not in Lean.

## What this changes for RSG1

- **Its reason stands, and no longer rests on computer algebra and work by hand,** for the ripples named above and for a ring of cells.
- Its words on whole round galaxies, on how a ripple ends and on how soon still rest on the two programs.
- The record's words "at rest only; the action is not stable" stand as they are.

## Checks

- [build.py](build.py) compiled LCC1 to LCC3 and LCC7 from source in an empty folder: ACCEPTED, 50 files, no `sorry` ([build.out](build.out)).
- 18 of 18 printed theorems rest on Lean's three standard axioms alone.
- 6 of 6 wrong proofs refused, and a planted hole was seen ([MUTATE](LCC7_MUTATE.lean)).
- **One place of the frozen text changed at a time** (a sign, a factor 2, lam = 0 let in): in 6 of 6 the proof of the statement concerned is refused, and all before it still go through. This shows that the proofs hang on that place, not that the changed text is false: half the time in S5 would be right too.
- The frozen formulas gave the known answers by other routes, 7 of 7 ([out](lcc7_known.out)); with two wrong formulas put in, 3 of 7 fail ([out](lcc7_known_MUTATE.out)).
- **An independent reader** (another Claude, given the page, the statements and the action, not the result) worked out the equations, the rate and the bound again. Every sign and factor agrees; the bound in S5 is valid and about 16 times wider than it need be. No statement was found wrong. Seven places were found where the frozen page says more than the Lean text; this page says them as the text does.
- The frozen statements were not changed. Their altered versions were named on the frozen page in words and written in Lean after the proofs.

## What this does not say

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s.
- **The limit of short ripples is not the whole action.** S1 shows that the changes of the action go over into it, not that its solutions do. It matters for long times: a ripple of 10 kpc that lived as long as S5 allows would have a tilt that is no longer small (by hand, about 4.5 times the ripple in the clock's rate; less in proportion for shorter ones). In RSG1's days the tilt is 2e-6.
- **No smooth ripple with lam > 0 is shown to exist** except rest, so for S5 none is shown at all. S3 to S6 say what one would have to do. RSG1's ripple grown from nothing looks like one; a general start seems to have none, however short. For cells existence is proved (S7).
- **The time in S5 is not an estimate.** For RSG1's start and slopes up to 0.5 a0 it is about a million times longer than what the programs show, some 23,000 years instead of days. It proves that there is an end, not when.
- **A slope that passes every bound is left open** as a second way out. RSG1 saw slopes of at most a few a0. For cells there is no such way.
- **That a ripple which lasts becomes small at every place** is not proved, only what S6 says.
- **The metric is held flat.** How gravity answers the ripple is left out (RSG1: a part in a thousand). That gravity's own part of the action does not change with the slices is textbook and not proved here.
- **The action's other fields are held even,** and their own equations are not asked for. They fix means over a whole slice; by hand that changes nothing here.
- **Not covered:** a single pulse that does not repeat; places where the push has already let go; round galaxies; ripples that bend or run in many directions at once.
- Lean checks the proofs, not the reading. The action was written by hand from RFM3's in LCC3.

Termination line: LCC7; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
