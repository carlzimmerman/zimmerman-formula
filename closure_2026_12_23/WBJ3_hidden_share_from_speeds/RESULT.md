# WBJ3 result: NO FIT by its own rule; every row lands on Newton's side, and the far pairs ask for twice the hidden stars of the near ones

2026-12-23. **Information only: adopts nothing, moves no gate word, changes no registered label.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone before any program; program and checks committed before a real pair was fitted.

A hidden third star makes some pairs faster than any bound pair can look. A boost shifts all speeds. So the whole spread of speeds can tell the two apart, where the middle value alone cannot. Here both are fitted at once, on U (inside 250 pc) and R (250 to 500 pc).

## Numbers

| | canonical | alt |
|---|---|---|
| U: boost A (0 Newton, 1 the law) | +0.26 +- 0.15 | +0.25 +- 0.14 |
| R: boost A | -0.20 +- 0.13 | -0.14 +- 0.11 |
| U: share of pairs with a hidden star | 0.255 +- 0.026 | 0.254 +- 0.028 |
| R: the same | 0.458 +- 0.035 | 0.456 +- 0.035 |
| both together, with WBJ1's systematic errors: A | -0.07 +- 0.19 | +0.03 +- 0.17 |
| errors above Newton / from the law | -0.4 / -5.6 | +0.2 / -5.6 |
| does the model describe the pairs? U / R | p 0.96 / **below 0.005** | p 0.95 / **below 0.005** |
| **word** | **NO FIT** | **NO FIT** |

- **All eight rows on both footings would read NEWTON SIDE,** 4.4 to 6.5 errors from the law. But the model does not describe the far sample, and the rule written beforehand then allows no word. These numbers are information, not a verdict.
- **U is described well.** Alone it lies 0.9 / 1.2 errors above Newton and 2.5 / 3.6 below the law, systematic error included.
- **The far pairs ask for a share of 0.46, the near ones for 0.25;** the published share is 0.18. The close pairs of [WBJ6](../WBJ6_close_pairs_control/RESULT.md) give the same two shares, 0.21 and 0.48. Farther away Gaia finds fewer companions, so more of them stay hidden; the size of the step is what that would look like.
- **The motions do not show that many** ([WBJ4](../WBJ4_hidden_share_from_motion_changes/RESULT.md)). Both hold only if the hidden stars left are of the slow kind.

## Why R does not fit

Its pairs do not repeat and do not clump. The misfit is the same in random halves of the sample, so it is in the model. In the weak-pull bins there are too many middling speeds (0.65 to 0.95 of circular) and too few slow ones, but no surplus of fast ones; in the strong-pull bins the reverse. Looked at afterwards (`wbj3_after.py`): letting the widest pairs have rounder orbits than the close ones takes away a fifth of the misfit (e^0.9 against e^1.7); other shares or mass scales take less. In none of these does R want a boost (A between -0.5 and 0.0). U leans the same way (e^1.2 against e^1.7) without needing it.

## What it means for WBJ1

At the shares found here, straight lines through [WBJ1](../WBJ1_two_samples_ordinary_causes/RESULT.md)'s repaired skies give z_N +1.5 / +1.7 and z_B -2.4 / -2.8, LEANS NEWTON on both footings (`wbj3_shares.py`, afterwards, no vote). WBJ1's word stays as it is.

**So the middle speeds say "halfway", the whole spread says "no boost, more hidden stars".** They use the same pairs and must not be counted as two tests.

## Checks

K1: 24 skies per case made by WBJ1's own route give back A within 0.05 and the share within 0.02, with honest errors (scatter over quoted error 0.9 to 1.2). K2: middle speeds of engine and long way agree within 1.3 per cent in all bins used. Twenty-four random starts find the same best point (`wbj_starts.py`).

Guess beforehand: share 0.10, A 0.4. Both wrong.

## What would change it

A model that fits the far sample: orbits whose shape changes with separation, with that change measured from the directions of the motions, not from their sizes. Not run again on these pairs with the same model.

## Files

`wbj_mix.py` (engine, also for WBJ5 and WBJ6), `wbj3.py`, `wbj3_after.py`, `wbj3_shares.py`, `wbj_starts.py`, their `.out` and `.json` files, `DEPARTURES.md`. Hidden stars after arXiv:2612.01848, with the catalogue's cut on fast pairs.
