# SYN17 RESULT: with no outside pull in the law anywhere, NO GATE IS LOST; the least L* rises to 28.4 / 29.2 pc if Pal 14 counts

| | canonical | alt |
|---|---|---|
| **A. Least L* from Pal 4, Pal 14, NGC 2419** (adopted: 24 pc) | **L* MUST MOVE**, 28.41 pc | **L* MUST MOVE**, 29.24 pc |
| over the three star-mass priors | 13.1 to 28.4 | 13.7 to 29.2 |
| without Pal 14 (post hoc) | 20.8, no move needed | 21.8, no move needed |
| **C. The card** | **COSTS NO GATE** | **COSTS NO GATE** |

2026-12-22. Information only; adopts nothing; moves no gate word. Rules `../FROZEN_CRITERIA_SYN16_SYN17.md` (ea00678ea7, alone, first). kappa = 1/2, 5.41 and L* FITTED. Footings graded apart, never pooled.

## In plain words

Form B's rules already say it: "There is no external field effect" (PAPER72, on hosted dwarfs). The outside pull comes back in only through the action's static equation, and in a few places of the record that used it. This lane takes it out everywhere and counts the cost.

**The cost is small.** No gate falls. One fitted number is squeezed: three outer star clusters were used to set the least screen length L*, with the Milky Way's pull helping to calm them. Without it the screen must do more. The floor of 28.4 / 29.2 pc is **not new**: T1 (`rebuild_2026_10_22/T1_efe_strength`) had 28.42 / 29.25, and this lane confirms it with D10's own code. It rests on Pal 14, which PAL1 later called NOT EVALUABLE because of tides. Without Pal 14, 24 pc is fine.
**One door closes for good:** the wide binaries (G2). Their band (1.16 to 1.18 / 1.19 to 1.23) is the law with the Milky Way's pull in it and no screen. With neither, the law gives 1.62 / 1.68 at 20,000 AU against a measured 1.14 +- 0.06 / 1.16 +- 0.06, far too much; with the screen it gives Newton. G2 fails already, so its word does not change.

**So form B's rule stands on the card as it is. What is missing is an action that contains it.**

## C. Gate by gate

| gate | outside pull in its number? | without it |
|---|---|---|
| G1 Cassini | yes, it makes the quadrupole | zero quadrupole: PASSES (by symmetry, not rerun) |
| G2, G15 wide binaries | in the band and the registered label | screened: Newton. G2 FAILS and G15 NOT DECIDED as now (recomputed) |
| G6 outer clusters | yes (D10) | PASSES with L* at or above 28.4 / 29.2 pc, or at 24 pc without Pal 14 (recomputed) |
| G12 Milky Way curve | yes, 1.191e-12 m/s^2 | moves by 0.01 km/s inside 30 kpc (recomputed, baryons as a point): word as now |
| G3, G4, G5, G9 solar system, waves, slip | no; they use L* | a larger L* only brings them closer to Newton (reasoned, not rerun) |
| G10a to d, G11a to c | no (isolated law; G11a with rule 6) | as now |
| G16 pulsars, vertical field | no (PSR1: isolated) | as now |
| G0b, G7, G8, G13, G14 | no | as now |

## B. The dwarfs, at the larger L*

RB2's own program, screened reading, medians in dex (canonical / alt); above zero means the dwarfs move faster than forecast. Only the screened reading depends on L*; RB2's graded reading has no screen.

| class | 24 pc | 28.4 / 29.2 pc | 90 pc |
|---|---|---|---|
| Milky Way ultra-faints | +1.13 / +1.12 FAILS HIGH | +1.24 / +1.25 FAILS HIGH | +1.89 / +1.90 FAILS HIGH |
| bright M31 dwarfs | +0.29 / +0.25 FAILS HIGH | +0.30 / +0.26 FAILS HIGH | +0.44 / +0.41 FAILS HIGH |
| Coma diffuse galaxies | +0.33 / +0.28 CONSISTENT | the same | the same |
| Milky Way classical dwarfs | +0.30 / +0.26 CONSISTENT | +0.31 / +0.27 CONSISTENT | +0.50 / +0.48 FAILS HIGH |

No class changes its word at the new L*. The ultra-faints, already the worst, get 0.11 / 0.13 dex worse.

## D. What speaks for and against taking it out

- **For:** the straight discs (SYN15), and the dwarfs. With the action's outside pull (EFR1, rule R1) the ultra-faints, the bright M31 dwarfs and the Coma galaxies all move further from the data; EFR1 marks rows 35 and 37 BREAKS (Coma +1.12 dex).
- **Against (not gates, not redone here):** T1 found that one lens sample (isolated galaxies with measured redshifts) prefers some outside pull over none, chi2 worse by 8.95 / 11.29 without it. That was for the law without rule 6's edge, which also lowers the outer lensing. The record also carries an amplitude read from Chae's fits to rotation curves, 0.76 +- 0.16 / 0.88 +- 0.15 of the expected pull; T1 marks it NOT A DETECTION, and this record's own look at the same curves had no power (EFT1, EFT2).

## Checks

- D10's stored values come back from the same script: 21.68 / 22.85 pc. Cells solved again with the Milky Way's pull equal D10's table exactly. Worst residual of the new solves 1.0e-10.
- RB2's stored medians come back exactly at its own L*.
- Other choices for the floor, no outside pull: binaries 0 to 0.5: 24.6 to 32.9 / 25.3 to 33.5; virial and Wolf estimators 30.8 to 31.9 / 31.4 to 32.8; all four clusters 26.1 / 26.9.
- No blind repeat: the main number was already on record from two older programs (E4 28.85 / 29.12, T1 28.42 / 29.25).

Expected before any number: L* MUST MOVE 0.8 (28 to 32 pc); COSTS NO GATE 0.75.

Files: `syn17_floor.py`, `syn17_dwarfs.py`, `syn17_card.py` and outputs.

Termination line: SYN17; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
