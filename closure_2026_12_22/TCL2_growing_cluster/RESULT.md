# TCL2 result: a growing round cluster does not escape. Under the threshold clock its halo settles on form B's law or below it, for every loss time: SHUT on both footings, FRAGILE at 50 kpc

2026-12-23. Criteria 5b7a639488, committed alone; program and known answers d9676d874f, before the grid; `DEPARTURES.md`. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are graded apart, never pooled. Cold dark energy, never a particle.

## In plain words

- **The question.** TCL1 found that a settled cluster halo of the threshold clock is too light by a factor of five at 100 kpc. One way out was left: cold matter that never settles, because fresh matter keeps falling in.
- **The test.** I grew round clusters from redshift 30, with fresh cold matter falling in all the time: 5 loss times, 3 amounts of sideways motion, 3 histories, 2 kinds of cluster, 2 footings, 180 runs.
- **The answer.** With a loss of energy the halo comes to rest on the law, within 1 to 2 per cent in most runs. Without one it stands below the law. In no run and at no moment of the last 2 Gyr did the cold mass inside 100 kpc come within two errors of the real clusters' mean.
- **Why.** Once the push sets in it nearly cancels the pull, so fresh matter drifts in instead of falling fast. There is no strong stream that could press the core together (blind program: 357 km/s without a loss, 1,149 without a push).
- **So for round clusters the last way out is closed.** This clock makes the halo that form B's law wants, in clusters too. Real clusters hold five times more in their middle. One equation for all cold halos would need something more there.

## The words

C is the distance to the real clusters at 100 kpc in errors, at the kindest history and sideways motion. From 5 it is SHUT.

| loss time, Gyr | canonical | blind | alt | blind |
|---|---|---|---|---|
| 0.5 | SHUT 9.36 | SHUT 9.32 | SHUT 8.66 | SHUT 8.64 |
| 1 | SHUT 9.35 | SHUT 9.33 | SHUT 8.66 | SHUT 8.62 |
| 2 | SHUT 9.35 | SHUT 9.31 | SHUT 8.66 | SHUT 8.63 |
| 4 | SHUT 9.37 | SHUT 9.28 | SHUT 8.40 | SHUT 8.12 |
| none | SHUT 9.67 | SHUT 9.58 | SHUT 9.05 | SHUT 8.84 |
| **the program's word** | SHUT FOR EVERY LOSS TIME | the same, FRAGILE | SHUT FOR EVERY LOSS TIME, FRAGILE | the same, FRAGILE |
| **the lane's word (the milder one)** | **SHUT FOR EVERY LOSS TIME, FRAGILE** | | **SHUT FOR EVERY LOSS TIME, FRAGILE** | |

**FRAGILE** comes from one row, 50 kpc. There only 8 of 12 X-COP clusters stand clear of their own errors, where 9 are asked for. The real data do this, not the runs. In my program canonical passes that row (9 of 12); the milder word counts. In the blind program one more row turns one word: stars twice as heavy at 4 Gyr on alt (4.99).
No other row turns a word: 150 to 300 kpc, masses 20 per cent lower (7.4 / 6.5 at least), a common error of 0.3 (6.4 / 5.8), one error for both ways of weighing (6.8 / 6.1), a smaller extra term, twice the shells.

## How far from the law the runs stand (100 kpc)

ln of the cold mass over the law's; the real clusters stand at 1.43 (X-COP) and 1.86 (CLASH) on canonical, 1.32 and 1.73 on alt.

| loss time | canonical, all 18 runs | alt, all 18 runs |
|---|---|---|
| 0.5 to 2 Gyr | -0.00 to +0.01 | -0.04 to +0.01 |
| 4 Gyr | -0.10 to +0.01 | -0.84 to +0.12 |
| none | -1.07 to -0.03 | -1.81 to -0.03 |

The largest value at any moment: 1.14 times the law on canonical, 1.43 on alt; needed are 2.6 and 3.9 times, or 2.3 and 3.4.

## Control and known answers

- **Control: the same program without a push makes real clusters.** At sideways motion 0.35 it gives 5.3 and 6.0 times the law's mass on canonical, where the real ones have 4.2 and 6.4 (C -0.5; blind -0.9). With less sideways motion ordinary halos come out too heavy in the middle (C -3.1 and -5.1). Ordinary halos have no trouble here.
- A halo at rest on the law stays 5 Gyr. A uniform ball turns round when the textbook says, within 0.2 per cent. Two streams lose their speed as the rule says. Twice the shells and half the step move the result by 0.05 at most in the four runs of the check. Without a loss single runs are noisy: up to 0.38 in the blind program.
- Sabotage: with the push switched off the program refuses SHUT, exit 1.
- **Blind program** (`../TCL2B_blind_growing_cluster/`), from the frozen page alone, own code: the same word for every loss time on both footings. It adds FRAGILE on canonical. Its shell number and step were set after a few trial runs whose results it saw, like mine (`DEPARTURES.md`, D1).

## What this means for a slow loss of energy (HEQ5)

A time tau that lets galaxies' halos settle lets the clusters' halos settle too. Then they hold what the law gives, a fifth of what is measured at 100 kpc. So whatever HEQ5 finds for galaxies and for passing clusters, no tau between 0.5 and 4 Gyr gives round clusters their cores.

## Against this result

1. **Round clusters only.** Lumps, threads and mergers could bring matter in faster. That is the largest gap. For any shape only TCL1's ceiling holds, and there the word is CANNOT TELL (4.80 / 3.72).
2. The gas and stars are put in by hand with the measured profile. The blind program changed the inner part by factors of four and five: no effect on the word.
3. The control works at one amount of sideways motion only. The word is the same at all three.
4. The loss rule is made up (HEQ5's). A core that breathes as one is not slowed by it.
5. The common error of each way of weighing, 0.2 of the total mass, decides the size of C.

Files: `tcl2_grade.out`, `tcl2_check.out`, `tcl2_MUTATE.out`; source `tcl2.c`, `tcl2_lib.py`, `tcl2_grid.py`, `tcl2_check.py`.

Termination line: TCL2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
