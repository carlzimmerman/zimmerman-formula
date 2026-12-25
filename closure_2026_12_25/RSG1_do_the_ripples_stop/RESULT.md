# RSG1 result: they do not stop. A large ripple runs on until the equations have no further answer

2026-12-25. [Page](FROZEN_CRITERIA.md) b7c5b4f205 and [amendment A1](AMENDMENT_A1.md) 09a79dfeef, each committed alone; [departures](DEPARTURES.md) D1 to D6. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED. Footings canonical / alt, never pooled. No data were read.

*(25 December, later: with one term of the push changed the sign that drives this is turned round, and small ripples ring instead: [STA1](../STA1_a_push_that_redshifts/RESULT.md). That is another action, and since that afternoon the one on record; the words of this page stand for RFM3's, on record until then.)*

**The word, canonical and alt, at lam = 0.001: THEY DO NOT STOP.** Two programs, the second one blind. One known answer of the page, (c), is missed: it asked for something these equations cannot give, which was said and put right before the runs (A1).

**In plain words.** [EWG1](../../closure_2026_12_24/EWG1_extra_wave_around_a_galaxy/RESULT.md) found that small ripples of push and clock round a galaxy grow. One could hope that they stop at some harmless size. They do not. A ripple gets faster as it gets larger. Where the clock runs fastest the push is stretched flat, and at that moment there is no clock rate left that satisfies the equations.

## What forbids stopping

For ripples much shorter than the galaxy the full equations are short, with nothing assumed small in the ripple (N the clock's rate, s the slope of the push along the ripple, theta the spreading of the slices):

    N P(s) = Q,   d theta/dt = N'',   ds/dt = -(lam/(8 pi G Q)) (N^2 theta')'

**One quantity can only rise:** the sum of theta times s over the ripple. Its rate is a sum of two squares with positive factors, and is zero only at rest. A ripple that rings would have to bring it back; one that stands still would have to hold it. Both are impossible at every size, in every direction to the push. The only other way is a ripple that dies out exactly, and the smallest touch throws it off. The algebra is checked by computer; the second worker found another quantity that does the same. *(25 December, later: that the quantity cannot fall, and that nothing rings, stands or travels, is now [proved in Lean](../LCC7_ripples_of_any_size/RESULT.md), for plane ripples that repeat, in the limit of short ones, and for rings of cells. That the smallest touch throws a dying ripple off is not.)*

**On any grid the end comes in a finite time.** That is shown by hand for every start in which the quantity is positive, and seen in all runs.

## What the runs show

| start | how many | last |
|---|---|---|
| smooth, 1 per cent, pulls 0.3, 1 and 10 a0, 0, 45 and 80 degrees to the push | 27, and 8 with space cut in two other ways | none |
| rough, 0.1 per cent | 2,400 | none |
| whole round galaxies of 1e10 and 1e11 Msun, calm charge in place | 23 | none |
| **control: lam with the other sign** | 9 smooth, 1,600 rough | **all ring on at their first size** |

**How it ends.** Along the push, its slope reaches zero where the clock runs fastest, at 3.1 times its even rate for a pull of 0.3 a0, and the push lets go. At an angle, the clock's rate runs to infinity there.

**How soon.** That depends on the shortest ripple present, because one half as long grows four times as fast:

- A ripple of 10 kpc at 0.3 a0, grown from nothing and with no shorter ones in it, goes from 1 per cent to the end in 4.45 growth times: 5.8 / 7.0 days (second worker only).
- The page's own start, a plain wave, ends after 1.98, 1.06 and 0.72 growth times on 8, 16 and 24 cells. The finer the ripples allowed, the sooner, with no limit. **The equations are of the kind of heat running backwards:** what happens next hangs on ripples too short to see. That a general start has no future at all, however short, is what the tables look like; it is not proved.
- In a galaxy of 1e11 Msun the slowest ripple held inside the charge ends in about half a growth time on 16 cells, which is 0.40 / 0.40 years.

## The two ways

The [second worker](../RSG1B_blind_large_ripples/REPORT.md) had the action, EWG1's rate for small ripples and the question. It found the same equations, the same word and the same two ends. Times at the same shortest ripple agree to 5 per cent on 16 cells and 2 on 24; the gap on 8 cells is traced (D5).

Known answers: EWG1's rates come out in patches (to 0.3 per cent) and for whole galaxies (to 0.5 per cent); kept quantities to 5e-7; half the step changes nothing in the fifth digit.

## What is left out

At the largest ripples, 10 kpc: the change of the push's flux across one ripple, 8 to 9 per cent (it is in the galaxy runs, and shrinks with the ripple); the metric's answer, 0.1 per cent of the rate; the tilt of the slices, 2e-6; the weight of the push's own energy, 1e-13. Stars and gas do not feel the ripple.

## What this means

- **On the action on record a galaxy at rest has no future once it is touched.** The ripple does not settle into something one could look for in the sky. This says more than the record's words "at rest only; the action is not stable", and changes none of them.
- **The law at rest and its Lean proofs stand** for what they say.
- **A theory of galaxies needs another action.** One term is known that keeps small ripples small ([CCT1](../../closure_2026_12_24/CCT1_can_one_term_steady_the_action/RESULT.md)); it is not on record, misses its own page's line, and leaves the three other failures.
- No win for anything: ordinary cold matter has no such ripple.

## Not covered

lam = 0, or so small that the density counts; ripples that bend or run in many directions at once; what comes after the end, if one changed the theory there; form B, whose action is another one.

Expected before: THEY DO NOT STOP (0.9). So it is.

Files: `rsg1_algebra.py`, `rsg1_plane.py` (with CONTROL), `rsg1_galaxy.py`, `rsg1_compare.py`, their `.out`.

Termination line: RSG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
