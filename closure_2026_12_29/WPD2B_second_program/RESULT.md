# WPD2B result: the second program finds the same ceiling, 1.21, and the law fails there too

2026-12-29. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Pairs of numbers are canonical / alt, never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it. Same pairs as [WPD2](../WPD2_hidden_stars_left_free/RESULT.md) and [WBM33](../../closure_2026_12_28/WBM33_the_widest_pairs/RESULT.md): no new vote.

A second program was written from [one page](BRIEF.md) and run on eight shuffled lists: the real one and seven made up. Its writer did not know which was which. The key was locked first (`KEY_HASH.txt`) and opened after its report, [SECOND.md](SECOND.md), was in.

## The key opened

| list | what it was | second program: ceiling; misfit | its word (line 13.6) | first program: ceiling; misfit |
|---|---|---|---|---|
| **F** | **the real pairs** | **1.21; 27.3 / 38.1** | **both laws REJECTED** | **1.21; 26.9 / 35.6** |
| C | Newton, some hidden stars, rounder orbits | 1.06; 64.9 / 80.4 | both rejected, right | 1.11; 46.5 / 58.5 |
| D | Newton, some hidden stars | 1.11; 31.5 / 40.6 | both rejected, right | 1.22; 21.0 / 27.8 |
| E | Newton, one pair in three with a hidden star | 1.26; 18.2 / 22.9 | both rejected, right | 1.32; 8.8 / 11.0 |
| A | canonical law | 1.54; 7.1 / 8.7 | allowed, right | 1.51; 0.7 / 0.0 |
| **B** | canonical law, some hidden stars, rounder orbits | 1.29; 14.7 / 19.0 | **canonical rejected, WRONG** | 1.42; 2.5 / 6.5 |
| G | alt law, some hidden stars | 1.67; 5.2 / 5.5 | allowed, right | 1.68; -2.1 / -1.6 |
| H | alt law, many hidden stars | 1.72; 1.8 / 1.8 | allowed, right | none under 1.7; 1.0 / 1.6 |

## Why B went wrong

Looked into after the key was opened: 480 more skies made by the first program were read by the second (`cross.out`). **Its line is too low for skies it did not make itself.** It rejects the true law in 28 of 420 (18 of 240 canonical, 10 of 180 alt), 7 per cent, where at most 2.5 were asked and its own skies gave about 1. Its ceiling line holds: under the true pull in 18 of 420.

**What that does to the answer.** The highest misfit of a true law in those skies is 22.4 for canonical and 19.0 for alt. The real pairs give 27.3 / 38.1, above all of them. So the law still fails in the main row. With true masses 3 per cent lower canonical falls to 21.9, just inside that tail; 6 per cent lower, 17.1. Alt stays outside at both (31.4, 25.4).

## Joint word

**THE LAW FAILS EVEN WITH HIDDEN STARS FREE, in two programs.** For canonical it hangs on our masses being right to about 3 per cent; for alt it does not at 6.

## Limits

- **Not fully blind:** the writer had been shown the first program's answer among the last commits. That is why the lists were shuffled.
- The physics put in (law of orbit sizes, 5 per cent scatter of masses, errors squared x 1.17) came from the same page for both programs, so an error there is shared.
- Kicks that know the orbit, and pairs that are not in steady state, were tested by neither.

Files: `BRIEF.md`, `SECOND.md`, `LINES.md`, the second program and `out/`; `first_program_on_the_lists.out`; `cross_make.py`, `cross_read.py`, `cross.out` (by the first program's writer, afterwards).
