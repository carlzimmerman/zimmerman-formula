# FDS1 result: IT LIES DOWN, on both footings, in two programs. A flat galaxy run forward in time ends with the calm charge flat on its disc, so the Milky Way's failure stands for a galaxy that forms, not only for one at rest

2026-12-25. [Page](FROZEN_CRITERIA.md) 3daa08972b (alone, before the programs), [departures](DEPARTURES.md), numbers in [`fds1_grade.out`](fds1_grade.out), every run in [`inputs/runs.txt`](inputs/runs.txt). **Adopts nothing, moves no gate word.** Paper: [FDS1N](../FDS1N_flat_disc_paper/flat_galaxy_run_forward_2026.pdf), [10.5281/zenodo.25622083](https://doi.org/10.5281/zenodo.25622083). kappa = 1/2 and 5.41 FITTED; K, q, w_b by hand and not touched. Footings canonical / alt, never pooled.

**The question.** The calm-charge form loses the Milky Way because calm charge at rest lies on the disc ([MWF1](../MWF1_milky_way_with_free_ordinary_matter/RESULT.md)). That was worked out for charge already at rest. If a growing halo never got that far, the failure would rest on a state that is not reached. This lane ran it.

## The words

Share of the flat shape in the last billion years (1 = flat on the disc, 0 = round); 0.7 or more in 3 of 4 is IT LIES DOWN, 0.29 / 0.35 or less in 3 of 4 with a strength of 0.8 to 1.25 is THE MILKY WAY COMES BACK.

| growth | canonical: share, strength | alt: share, strength |
|---|---|---|
| supply 20, slow (0.5) | 1.000, 1.000 | 1.000, 1.000 |
| supply 20, fast (1) | 1.000, 1.000 | 1.000, 1.000 |
| supply 60, slow | 0.999, 1.001 | 1.000, 1.000 |
| supply 60, fast | 1.000, 1.000 | 0.999, 1.000 |
| **word** | **IT LIES DOWN**, no row turns it | **IT LIES DOWN**, no row turns it |
| the Milky Way there | chi-square 67.4 (round 43.8, halo 39.4) | 65.5 (round 41.4, halo 39.4) |

It is quick. Over the first billion years of the flat stage, while the disc is still growing, the share is 0.92 to 0.95 already; from 5 billion years on it stays above 0.99. The charge near the Sun ends with no random motion to speak of.

"Flat" does not mean a thin sheet of everything. Half the calm charge near the Sun lies more than about 1.7 to 2 kpc from the plane, as the law at rest asks.

**The second program agrees.** A blind one, written from a description of the physics and the page, starting from the same shells and the same table of ordinary matter ([FDS1B](../FDS1B_blind_flat_disc/RESULT_BLIND.md)), gives 1.002 / 1.001 for supply 20, fast. With the meetings switched off at 3 billion years it gives 0.60 / 0.62, the first program 0.60 / 0.64.

**A fault it brought to light (D13).** In that last case the programs first disagreed: 0.25 / 0.21 here. The step of 0.0005 billion years, chosen with meetings on, slowly feeds energy into the layer when nothing damps it. Known answer 4 could not show it, because it was run with meetings and measured against the field's energy, a thousand times larger than the motion. Every run with few or no meetings was made again at half the step; the old ones are void and kept in [`inputs/runs_void.txt`](inputs/runs_void.txt). The voting runs have their meetings: at half the step, on the finer grid and in the blind program they give the same.

## Known answers

All pass on both footings: the flat reference is MWF1's own field (speeds within 0.16 per cent, pulls within 0.15); round matter through the whole program ends on the galaxy law within 0.005 dex and within 0.004 of the round program (supply 60, beside: 0.026 and 0.012); the flat state left alone for 2 billion years stays (1.000 / 1.001) and keeps its energy to one part in 100,000; without push and meetings the share is 0.32 / 0.32, with 2.9 / 2.8 times the pull (neither shape describes that pull: the share says only "not flat"). The algebra has a Lean file with seven theorems, and four altered ones are refused ([lean](lean/)).

## Attempts to turn it

| row | canonical | alt |
|---|---|---|
| grid twice as fine in the middle, half the step, supply 20 | 0.999 | 1.000 |
| grid twice as fine in the middle, half the step, supply 60 | 1.000 | 1.000 |
| twice the bits, supply 20 | 1.000 | 1.000 |
| twice the bits, supply 60 | 1.000 | 1.000 |
| a third of the meetings, supply 20 | 1.011 | 1.007 |
| a third of the meetings, supply 60 | 1.011 | 1.007 |
| ordinary matter late (4.75 to 7.25 billion years), supply 20 | 1.001 | 1.000 |
| ordinary matter late (4.75 to 7.25 billion years), supply 60 | 1.000 | 0.999 |
| half the step alone (no vote) | 1.001 | 1.000 |
| a third of the meetings and half the step, supply 20 (no vote) | 1.009 | |
| other random numbers (no vote) | 1.001 | 1.001 |
| halo that spins as usual ones do (D10, no vote) | 1.014, strength 0.99 | 1.011, strength 0.99 |
| halo that spins two to four times as fast (D10, no vote) | 1.270, strength 0.89 | 1.299, strength 0.87 |

## Could rarer meetings save it? No (after the fact, no vote)

Supply 20, fast; K changed from the start. The Milky Way allows a share of 0.29 / 0.35, and only with a strength near 1.

| K, cm^2/g | canonical: share, strength, km/s at 20 kpc | alt |
|---|---|---|
| 0 | 0.23, 0.54, 149 | 0.20, 0.54, 151 |
| 1 | 0.30, 0.66, 152 | 0.38, 0.67, 154 |
| 5 | 0.90, 0.88, 158 | 0.87, 0.90, 163 |
| 15 | 1.15, 0.88, 165 | 1.14, 0.89, 170 |
| 50 | 1.01, 0.99, 187 | 1.00, 1.00, 195 |
| 500 (the model) | 1.00, 1.00, 186 | 1.00, 1.00, 194 |

With few meetings the charge does not settle, and charge that has not settled does not make the law: the galaxy turns far too slowly at 20 kpc (about 211 is measured). One field step in 43,000 was left unsolved in each of two of these runs, with an error near 1e-5; none in the vote. At K 1, 5 and 15 the two shapes describe the pull badly (chi-square 27 to 72 for 12), so read the share there as a rough number. **Meetings that stop at 3 billion years,** after the round halo has settled, leave 0.74 / 0.76 (slow) and 0.60 / 0.64 (fast). So the push alone brings settled charge most of the way as the disc grows; the meetings of the flat stage only finish it. For slow growth it passes 0.7, and there, by the page's letter, settling has no part in the word.

## What this does not show

- One Milky Way, with a fixed smooth disc: no bar, warp or arms, no lumps falling in. By the rows with a late disc the charge would lie down again within a billion years or two; that was not run.
- The push is taken as settled at every moment. The action's own fast motion ([EWG1](../EWG1_extra_wave_around_a_galaxy/RESULT.md)) is not in it, and nothing here mends it.
- MWF1's word itself is FAILS by a hair against STRAINED, and an error common to all 43 pulls softens it. What this lane adds is that the shape it was computed for is the one the charge reaches.
- **The line of 0.29 / 0.35 is for independent errors of the 43 pulls.** With a shared error of 5 per cent, which MWF1 calls fair, the Milky Way allows about 0.45 / 0.44, with 10 per cent 0.62 / 0.53 ([`fds1_limit.out`](fds1_limit.out), after the fact). The voting runs, near 1, are far above in every case; the runs whose meetings stop at 3 billion years (0.60 to 0.76) are above at 5 per cent, but at 10 one of the four is not.
- It is no test of form B, whose round reading has no charge that could lie down, nor of ordinary halos.
- The vote was not blind to a coarse first run, void for its step (D1).

**What is left of the calm-charge form:** the law of a lone round galaxy at rest, as on record. To pass the Milky Way it would need something that holds the charge up beside a disc. A charge that resists being squeezed ([JLY1](../JLY1_calm_charge_that_holds_its_shape/RESULT.md)) is the one trial on record; it is no repair by its page's letter.

**To repeat it:** `python3 rebuild.py canonical 20 1` builds both programs from this folder and runs one growth. Tried from a copy of the folder on 25 December with a strict compiler: share 1.000, 202.1 km/s at the Sun.

Termination line: FDS1; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
