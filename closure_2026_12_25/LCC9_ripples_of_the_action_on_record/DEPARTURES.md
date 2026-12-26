# LCC9: where the work left the frozen page

2026-12-25. [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md) and [LCC9_Statement.lean](LCC9_Statement.lean) were committed alone before any proof and have not been touched since.

## 1. Q7 as frozen is false, by one missing word. My mistake

After the independent reader had been through the statements I added to Q7 (b) that the potential vanishes too, "v t = 0". A wave (`Wave`) asks the heights of clock and flux to be smooth in time. **It does not ask that of the potential's height v.** So this passes as a wave with its crests across the push: clock and flux zero, and a potential that is zero at all times but one, where it jumps to 1 and back. At that instant the potential has no slope, Lean's `fderiv` then reads 0, and the equations hold. Q7 (b) says v = 0 at all times, and that is false for it.

It is a hole in the wording and not a ripple: no potential in nature does this, and clock and flux are zero in it.

What was done, as the criteria ask:

- `not_q7` proves in Lean that Q7 as frozen is false.
- `Q7s`, beside it, is Q7 with the missing word: v smooth in time at the times J. `q7s` proves it. Nothing else is different.
- By the letter of section 3 of the criteria the word is therefore PART PROVED, and stays so.

Q3, Q5 and Q6 ask every field to be smooth in place and time together, so they do not have this hole. Q4 is about one moment. Q8 gives smooth fields.

## 2. Added

- The frozen text is changed in seven places, one at a time, in a copy; the proof it should break must be refused. The criteria ask for such changes but do not name them. They are listed in [build.py](build.py).

## 3. Headings of the frozen text

- The words above Q3 and Q6 in the statement file say that flux and bending stay "below what the ripple had at any one time". The formulas say: below a bound set by the ripple's energy at any one time. A ripple may start with no flux and get some. The formulas count; [RESULT.md](RESULT.md) says it as they do. A second independent reader found this, and that Q7s is true by hand with nothing else missing in Q7.

Termination line: LCC9; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
