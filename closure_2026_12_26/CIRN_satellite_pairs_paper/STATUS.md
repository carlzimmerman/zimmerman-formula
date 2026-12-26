# CIRN: the paper on the satellite-galaxy test (CIR1)

**DRAFT, 26 December 2026. Not published. No deposit is approved, and none has been prepared.** INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. A blind writer of any test on satellites of big galaxies must not open this folder: it holds CIR1's numbers.

What it says, in short: the 2014 claim that satellites circle lone galaxies is not repeated in new pairs, in which SDSS lacks at least one of the three redshifts (28 of 66 against each other, the claim wants about 57), and no circling shows in 2,877 wider pairs out to 300 kpc. Within 150 kpc the wider rules cannot tell. The 2024 claim about the two heaviest companions of heavier galaxies stays open (0.592 +- 0.013). No word of CIR1 changes. It is no win for the law, which has no number for either claim, and no proof of ordinary halos.

- `satellite_pairs_2026.tex` / `.pdf`, the figures and `cirn_check.py`: the draft (now draft 3), and the results in it against the stored outputs (exit 0 only if all hold). Kept out of the public copy until the author has read them.
- `cirn_extra.py`: within 150 kpc, and brighter satellites, on the real and the simulated skies (`real`, `table`). Made after CIR1's reading; no vote.
- `cirn_places.py`: how often satellites stand on opposite sides at all. After the reading; no vote.
- `cirn_own_motion.out`: ordinary halos when big galaxies move by a further part of their halo's spread of speeds; made with CIR1's `READER/core_draws.py`, 20 draws each.
- `cirn_second_look.py`: looks made after the hostile readings: what the new pairs are made of (`pairs`), the look within 150 kpc by the frozen rule and the limits for whole discs there (`limits`), the 2014 choice by brightness (`bright`), which old pairs are the 2014 paper's own (`old`). No vote.
- `cirn_members.py`: the limits when the true satellites turn but keep their places, in both simulated skies. These are the ones the paper gives for "motions only". No vote.
- `cirn_listed.py`: TNG300 with its listed speeds and with the cores' speeds at one and the same moment: how much of the forecast's low number was our mistake. No vote.
- `cirn_curves.py`: shares by angle in the simulated skies, for the figures.
- `cirn_figures.py`: the two figures, from stored outputs. Kept with the draft.

## What came to light while it was written
Three mistakes on CIR1's result page, mended there in place and listed at its end: the further motion of big galaxies was taken in the wrong frame (0.3, measured against the whole halo, was added to skies that already move with the core), so the 2024 gap is smaller than forecast but not closed; a third paper named for the 2024 claim is about something else; the SAGA survey had looked for circling on new data before and was not named.

## What the hostile readings of drafts 1 and 2 changed
An independent reader went through both. No fault was found in the counts or the verdicts, and these faults in the rest. Each was checked in our own files or in the papers before it was mended.
- **The limit within 150 kpc** rested on one way of building discs: 13 or 14 galaxies in 100. If the true satellites keep their places and only turn, it is 23 to 26, and one galaxy in four is not firmly ruled out. By the frozen rule that look would be "cannot tell".
- **Draft 2 had turned false satellites too,** as the second program does, which made those limits too tight (20 to 22 in 100, and 5 out to 300 kpc, where it is 5 to 7).
- **The old pairs' lean** was called a weak spot of the result. But 11 of those 19 pairs are the 2014 paper's own, and the other eight split evenly.
- **"Nearly half of the larger gap was our mistake"** was too much. At one and the same moment of the simulation it is 35 to 42 per cent; the rest is another moment. Found by us and by the reader at the same time.
- **Measured motions of big galaxies** were put side by side though they are measured from different things. With the one number in the frame of our skies the 2024 gap is 1.6 to 2.5 errors, not 0.4 to 2.5.
- **The 2024 authors' own look** at moving galaxies was missing, and so were the strength they give and their stricter choice.
- **"Pairs that SDSS could not have used"** was loose: 57 of the 66 have a new DESI redshift, and a quarter of the second claim's new pairs were in SDSS beyond the old paper's limit.
- **One galaxy in four** is the mild reading of 2014; its own counts would need about 70 in 100.
- A reply was told in the wrong order; Andromeda's faint dwarfs are not tested; the limit of the second recount was not named beside ours.

`cirn_check.py` was tried by changing each number of the text in turn: 370 of 458 changes are caught. The rest are years, names, reference keys, file names, sizes of the layout and limits of the rules, read by eye.

## What a deposit would still need
1. The author's yes, after reading it. Then a dated decision file, committed alone first.
2. The archive, the Zenodo text and the licence notes (DESI DR1: CC BY 4.0, its acknowledgement is in the paper).
3. The paper's formulas proved in Lean, as for the star-cluster paper: that a galaxy's own motion drops out of D, the share for two companions seen from a moving galaxy, and one galaxy in four for half of all satellites.
