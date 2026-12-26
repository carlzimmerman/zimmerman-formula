# CIRN: the paper on the satellite-galaxy test (CIR1)

**VERSION 1.0, PUBLISHED on Zenodo by Carl's decision, 26 December 2026: doi:10.5281/zenodo.25668468, a new standalone record, CC BY 4.0.** Receipt: `CIRN_record.json`; both files fetched back from the public page are the same bytes as ours, and the archive from there passes its own check. A correction would be a new version of this record and needs its own yes. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. A blind writer of any test on satellites of big galaxies must not open this folder: it holds CIR1's numbers.

What it says, in short: the 2014 claim that satellites circle lone galaxies is not repeated in new pairs, in which SDSS lacks at least one of the three redshifts (28 of 66 against each other, the claim wants about 57), and no circling shows in 2,877 wider pairs out to 300 kpc. Within 150 kpc the wider rules cannot tell. The 2024 claim about the two heaviest companions of heavier galaxies stays open (0.592 +- 0.013). No word of CIR1 changes. It is no win for the law, which has no number for either claim, and no proof of ordinary halos.

- `satellite_pairs_2026.tex` / `.pdf`, the figures and `cirn_check.py`: the paper, and the results in it against the stored outputs (exit 0 only if all hold).
- `lean/`: the paper's formulas proved in Lean 4 (70 statements, 14 of them that a false version is false, and 14 altered ones refused; `lean/build.py` compiles all from source, `lean/build.out` is its last word). The mathematics only: no measurement, no sky, no verdict.
- `cirn_pairs.py`: writes the three tables of galaxies behind the main numbers, `cirn_companions.csv`, `cirn_pairs_2014.csv`, `cirn_pairs_2024.csv`. `cirn_recount.py` counts the three main numbers from them again with plain Python; it shares no code with the rest.
- `cirn_disc_shift.py`: big galaxies that move against their own disc. `cirn_disc_view.py`: how often two satellites on one thin disc go against each other, seen from any side. `cirn_limit_2014.py`: the 2014 paper's speed limit against its own table. Made with the files, no vote.
- `build_archive.py`, `archive_files/`, `CIRN_archive_2026.zip`: the archive, from committed files alone. `make_zenodo_text.py`, `CIRN.zenodo.json`: the text of the record. `CIRN_publish.py`: the kit that sent it, once; since the receipt is there it refuses to do so again.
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

`cirn_check.py` was tried by changing each number of the text in turn: 400 of 489 changes are caught (version 1.0). The rest are years, names, reference keys, file names, sizes of the layout and limits of the rules, read by eye.

## Version 1.0: what changed since draft 3
- **The big galaxy's own motion,** section 4: writing the formulas out exactly showed that it drops out of D only where nothing circles. Where satellites do circle, it cannot turn a counted direction round as long as it and the redshift error together stay below 35 km/s. The paper now says so. A look at a motion of 0.27 of the satellites' spread shows that it weakens a disc's pattern by 3 per cent.
- **0.554 was the second program's number** for pairs without all three redshifts from DESI. The count from the tables showed it. The paper gives the first program's 0.556 +- 0.021. CIR1's result page still has 0.554.
- New: the proofs, the three tables and the count from them, where the files are, two references brought up to date.

## What the third reader changed (the files, before they were sent out)
An independent reader went through the paper, the proofs, the archive and the record's text, and counted the three main numbers from the tables with a program of their own: the same numbers. No fault in a count or a verdict. Each point was checked in our own files before it was mended.
- **A sentence on the proofs was false as it stood.** 1 - a/180 is the chance for two satellites at fixed places on the sky and an axis in a random direction, our second way of building discs. For satellites that truly lie on one thin disc it is higher near opposite: 0.99 against 0.96 within 15 degrees (`cirn_disc_view.py`).
- **The rule p^2** for discs that hold a part of the satellites was proved for the second way alone and used for both. It is now proved for any way (`part_like_some`, `limit_is_the_root`).
- **535 and 1,593 were the second program's numbers,** not marked as such. The first program has 530 pairs (0.572 +- 0.021) and 1,600 (0.598 +- 0.013).
- **The simulated skies were made before the rules were committed** (08:25 to 08:28, and 08:38), and their numbers stand in the rules. The paper had told it the other way round.
- The scale of distances now stands in the paper and in the tables. The 3 per cent for big galaxies that move is said to come from one case. The record's text now names the forecast's 52 and the fast pairs that we cannot explain.
- The archive's readme names the folder to make first, the SDSS queries, and how Table 2 was made. The kit refuses to publish until every file that the paper calls public stands on GitHub as here.
- Then the reader went through the corrections. All 17 points mended; no fault left in the paper, the counts, the verdicts or the proofs. Two slips in the archive's readme and data check, mended: the rebuild was of the archive before the corrections, and one file named a plain download is not one.

## What the deposit holds and what was tried
On 26 December 2026 the archive, as it stood before the last corrections (b2f89e5b96), was unpacked in an empty folder, the downloaded data were linked in, and everything the paper leans on was run from there: 82 steps, none failed (our lists, the twelve skies, the forecast, both readings, all other choices, the verdicts, the known answers, the second program, the tables, the looks, the figures, the proofs). Every stored output came out again, files of numbers byte for byte, printed text the same but for run times. The parts that the corrections touched (the proofs, the three tables, the count from them, `cirn_disc_view.py`, both checks) were run once more from the finished archive, with the same outcome. The last-digit exceptions and what was not run again are named in the archive's `README.md`, "What was tried". Without one SDSS file that a stranger would not have (`kidsn.csv`) both readings come out the same bytes too. The choice of the real galaxies leans on three files of earlier lanes (`cgs1/near.npz`, `sup2/sdss.npz`, `dtf1_desi_tf/sga.csv`) that were linked in, not made again.

Left out of the archive on purpose: the 2014 paper's own table (`ibata2014_table1.csv`, theirs; it stays in this repository), the big lists and simulations (public, belong to others; addresses and checksums are inside), this page, and the kit.

## What was published
1. The paper `satellite_pairs_2026.pdf`.
2. The archive `CIRN_archive_2026.zip`, built by `build_archive.py` from committed files alone. Do not rebuild it over the published one: a changed paper is a new version.

The paper and its files went to the public repository first, since the paper says they are there. Nothing waits here.
