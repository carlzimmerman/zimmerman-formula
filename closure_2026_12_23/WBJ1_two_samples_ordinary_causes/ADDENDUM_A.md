# WBJ1 addendum A: the skies lacked one of the catalogue's cuts

2026-12-23, evening. **This part was written and committed before the new skies were made.**

**The fault.** The catalogue builder keeps a pair only if its relative motion is below that of a circular orbit round 5 solar masses, plus two errors (stage C). All 20,527 real pairs obey it, with a sharp edge. WBJ1's skies did not apply it. A Newtonian pair without a hidden star almost never comes near that speed, so the skies without hidden stars, and check K2, do not show the fault. A pair with a hidden star often does. WBJ1's skies therefore kept fast pairs that the real catalogue had thrown out. That makes the effect of hidden stars too large and Newton's sky too high. TRIP1, whose model is used here, lacks the cut too.

**The repair.** Every sky is made again with the cut (`wbj1_cut.py`), same seeds, same cases, same frozen rules and rows. The word that comes out replaces the one in `RESULT.md`, whatever it is.

**What I expect:** Newton's value falls, so the pairs move away from Newton's sky and nearer to the boosted one.

## What came out

The word changes: canonical from LEANS NEWTON to **LEANS BOOST** (on the line), alt from LEANS NEWTON to **NEITHER**, both FRAGILE. Numbers in `RESULT.md`; new files carry `_A`; the first ones are kept as they were (`wbj1_skies.json`, `wbj1_grade.json`, `wbj1_grade.out`, `wbj1_second_route.out`). The expectation above was right in direction.

With the cut, hidden stars raise the value about half as much: at share 0.179 by 0.017 canonical instead of 0.033 (joint number). TRIP1's own number (Newton's value 1.032 at that share) lacks the cut too and stands too high; its page gets a pointer here.
