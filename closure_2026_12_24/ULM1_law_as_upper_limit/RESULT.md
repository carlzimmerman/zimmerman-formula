# ULM1 result: no sign that the galaxy law is an upper limit. The frozen word is CANNOT TELL

2026-12-24. TEST lane, ideas 934, 935, 946 and 1000 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md). Rules, program and made-up skies committed before the reading (dc72cca323; one missing name mended in b3e6120fed before anything was read, see `DEPARTURES.md`). One program, no blind repeat. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Pairs are canonical / alt, never pooled.

**The idea:** charge at rest gives the law, motion can only lower the pull. Then discs should miss the law to the slow side only, and gas-rich discs should scatter more.

## Word, both footings: CANNOT TELL, FRAGILE (fresh discs alone read LIMIT FITS)
The main view and the second view disagree, and the rules then allow no other word.

| gain of LIMIT over EVEN in ln likelihood | real discs | even misses give (95 %) | an upper limit gives (95 %) |
|---|---|---|---|
| **edge less inside (main; tilt cancels)** | **-4.7 / -4.3** | -19.9 to -3.4 | +0.8 to +23.0 |
| edge | +9.9 / +9.4 (SPARC -0.9 / -1.2, fresh +10.8 / +10.5) | -10.6 to -0.5 | +0.1 to +19.7 |
| inside (control; no loss there in either) | +2.9 / +3.2 | -4.7 to +0.9 | the same |

| asked beside the word | answer |
|---|---|
| Does scatter grow with gas share? | **No:** +0.11 / +0.13, where +0.37 was the line and an upper limit gives +0.5 to +3.2 |
| Do misses lean to the slow side, edge less inside? | **No:** skew +0.27 / +0.28 (SPARC) and +0.25 / +0.25 (fresh), a mild lean the other way. An upper limit gives about -0.85 and -0.44 |
| Is the inside even? | No, in the fresh discs: skew -0.68. That is the clue to the edge |

## Why the fresh edges look one-sided (after the word, no vote, `ulm1_after`)
- The 14 lowest edges are low all the way in: edge -0.31, inside -0.25, edge less inside only -0.05.
- They are seen nearly face-on: mean tilt 44 degrees against 57. There a small tilt error makes a large speed error.
- They are not gas-rich (mean gas share -0.08), as they should be if a loss made the trend.
- Without them the edge gain is -0.1. At tilts of 65 degrees and more it is -0.4, skew +0.02.

So the one-sided edge is most likely tilt, not physics. That is a reading made afterwards and does not change the word.

## What it says about the front-runner
- **None of 300 made-up skies with an upper limit and widely varying losses reads as low as the real discs in the main view.** Losses that differ from disc to disc as widely as spins squared do not fit there.
- **Losses half as varied are still allowed** (19 per cent of such skies read as low). So a slow turning of the charge survives only if gas share tells its size quite closely.
- That shifts weight from a hidden cause that gas share follows loosely, such as birth spin, to causes that act through the gas itself, or to a law that reads both sides evenly.

## FASHI line widths (8,523 discs, no vote)
They do have a long tail to slow discs, but it is longest and widest in the gas-**poor** third (half width 0.107 +- 0.005 against 0.082 +- 0.003 in the gas-rich third). The upper limit asks for the opposite. Tilt and width-reading errors make such a tail too, so this counts for little.

## Attack
- The strength of the losses was taken from the front-runner's sizing (0.028 on average). Weaker losses would be harder to see.
- SPARC's listed errors are too large at the edge: the fit shrinks them to its limit of 0.4 times. The main view does not suffer from this (0.99 times).
- The trend itself stands: the slope on gas share is -0.064 / -0.061 in SPARC and -0.064 / -0.062 in the fresh discs, edge less inside. These are the discs it was found in, so this is no new evidence.
- Slope, middle misses and total scatter were known beforehand; the skew and how scatter goes with gas share were not.

Files: `FROZEN_CRITERIA.md`, `ulm1.py`, `ulm1_rules.out`, `ulm1.out`, `ulm1_after.py` and its outputs, `DEPARTURES.md`.

ULM1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
