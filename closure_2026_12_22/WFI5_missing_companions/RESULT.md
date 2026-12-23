# WFI5 result: why do lone red galaxies have fewer companions than simulated ones?

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. "Cold" means cold dark energy, never a particle. Footings are never pooled; none enters here.

## Answer

**The gap is real and is not a colour, star-mass or brightness fault. The survey can be blamed for at most a small part. What is left lies between "the simulation keeps too many" and "the companions were truly lost", and counting cannot separate those two.** The simulation is a serious suspect: 40 to 60 per cent of its companions at 30 to 60 kpc are ones it follows by formula after losing sight of them, and a second simulation without such a formula agrees with the sky inside 100 kpc.

Red hosts have 29 per cent fewer companions than in UniverseMachine, both inside 100 kpc (ln ratio -0.341 +- 0.022) and round hosts above log star mass 11.2 out to 500 kpc (-0.346 +- 0.025). All hosts together, no colour used: -0.369 +- 0.020 and -0.396 +- 0.026.

| cause | inside 100 kpc: share, word | heavy hosts, 30 to 500 kpc: share, word |
|---|---|---|
| (a) the survey misses them | 0.15 +- 0.06, **CANNOT TELL** [FRAGILE] | -0.06 +- 0.05, **DOES NOT** |
| (b) the simulation makes too many (upper limits) | no orphans 1.95 +- 0.13, Simba 0.96 +- 0.21: **EXPLAINS IT** [FRAGILE] | 1.22 +- 0.09 and 0.45 +- 0.14: **CANNOT TELL** [FRAGILE] |
| (c) wrong simulated galaxies are red | -0.08 +- 0.02, **DOES NOT** | -0.14 +- 0.03, **DOES NOT** |
| (d) companions' masses low near bright hosts | 0.04 +- 0.01, **DOES NOT** | 0.01 +- 0.01, **DOES NOT** |
| (f) hosts' star masses noisier on the sky (added) | 0.00 +- 0.01, **DOES NOT** | 0.00 +- 0.02, **DOES NOT** |
| (e) truly swallowed or stripped (what is left) | between -1.05 and 0.90, **CANNOT TELL** | between -0.03 and 1.19, **CANNOT TELL** [FRAGILE] |

**EXPLAINS IT for (b) means "large enough", not "shown".** Both numbers are upper limits by the frozen file. Taking out all orphans takes out twice too many.

Rows that change a word. (a) inside 100 kpc sits on its line (0.147, line 0.15): EXPLAINS PART in three rows (area 3000, DESI redshifts only, isolation without margin), DOES NOT in three (hosts not weighted, from 60 kpc, red by halo mass). (b) inside 100 kpc: CANNOT TELL if hosts are not weighted, with DESI redshifts only, or from 60 kpc. Heavy hosts: (b) EXPLAINS PART with DESI redshifts only; (e) EXPLAINS PART if hosts are not weighted or with DESI redshifts only. The areas 2600 and 3000 change only (a).

## Cause by cause

**(a) Survey.** Counting every target, with or without a redshift, finds 3.4 +- 1.8 per cent more companions inside 100 kpc than our weights put back, and none round heavy hosts (-0.3 +- 1.5). KiDS images show 1.6 +- 1.0 per cent missing from DESI's list inside 100 kpc; it is all at 30 to 60 kpc, where 12 per cent are missing against 4 per cent far out. The plain count of all targets less background reads higher, +9 per cent; 5.6 of those 9 have a known redshift elsewhere and cannot be companions (`wfi5_plain.out`). If all 9 were a loss the share would be about 0.3, EXPLAINS PART.

**(b) Simulation.** Orphans are 38 to 63 per cent of UniverseMachine's net companions at 30 to 60 kpc, 24 to 53 at 60 to 100, 2 to 23 at 250 to 500. 78 to 96 per cent of the net companions inside 250 kpc are true satellites of that host. Hosts that are satellites themselves are 3 to 5 per cent; leaving them out moves the gap to -0.30 and -0.32. Post hoc: the sky inside 150 kpc wants 0.31 +- 0.02 of the orphans kept (all hosts), and no single share fits all classes (chi-square 58 for 26). Heavy hosts at 250 to 500 kpc lack companions even with every orphan gone, so orphans are not the whole story there. As we read UniverseMachine's paper (its web version), it was not tuned to clustering closer than about 100 kpc, or 200 kpc for heavy galaxies: inside that its companions are a forecast. Simba, all hosts: -0.04 +- 0.05 inside 100 kpc, -0.21 +- 0.05 heavy. Its box is small (147 Mpc), its star particles coarse, and its finder merges close neighbours, which also lowers the count.

**(c) Colour.** The gap is larger without colour than with it.

**(d) Brightness.** Companions read 0.018 +- 0.006 mag fainter in DESI than in KiDS near red hosts. That moves the count by 1 per cent. A loss common to both sets of images would not show.

**(f) Star masses.** Three sets of masses give DESI a noise of 0.090 +- 0.006 dex for heavy red galaxies; the simulation already carries 0.081. A noise all three share would not show. Even 0.20 dex more would leave -0.27 and -0.22. WFI2's idea that noisy masses repair the heavy hosts is not supported by this measurement.

**Light red hosts with too many at 250 to 500 kpc** (+0.42 +- 0.07, no word): this comes with the isolation rule. Without any isolation it turns to -0.22 +- 0.04, while the gap inside 100 kpc stays (-0.36 +- 0.02). Simba agrees with the sky there (-0.07 +- 0.13).

## What it means

**"At equal company red galaxies look too strong."** Causes a, b and e all mean the same for it: not extra pull. But missing companions do not carry the whole of WFI2's 1.22 +- 0.07. Post hoc arithmetic with the repaired count: an ordinary red galaxy would look 1.17 to 1.27 times too strong above log star mass 11.2, 0.99 to 1.03 in the middle, 0.91 to 0.94 when light; plain mean 1.04 to 1.05. Part of the difference is the old count itself: unweighted hosts alone made the gap 0.08 too deep (`wfi5_endtoend.out`). WFI2's 1.22 was not measured again here. So: explained for heavy red galaxies; for the rest, not shown. The advice stands: compare at equal star mass.

**Speeds at equal star mass.** Taking the missing ones out of the simulation changes the pull read from the others' speeds:

| taken out | factor | word |
|---|---|---|
| at random; lightest first | 1.004 +- 0.004; 1.006 +- 0.004 | does not move them |
| orphans first | 1.122 +- 0.006 | MOVES THE SPEEDS |
| most stripped first | 1.069 +- 0.006 | MOVES THE SPEEDS |
| deepest in the halo first | 1.082 +- 0.005 | MOVES THE SPEEDS |
| slowest first (control) | 1.360 +- 0.008 | MOVES THE SPEEDS |

**WFI2's "the pull is ordinary" (1.02 and 1.06) therefore has a range below it.** If orphans are too many: 0.91 and 0.94. If the most stripped were lost: 0.95 and 0.99. If the survey loses them at random: unchanged. Every way tried lowers it or leaves it; none adds pull. With 0.31 of the orphans kept at random everywhere (post hoc) 0.90 and 0.94, with none 0.84 and 0.87. WFI2's error of 0.06 does not include this.

The law on ordinary matter makes no forecast for how many companions there are or where, so nothing here is for or against it. The ordinary-halo forecast is the simulation being tested.

## Checks

WFI2's nine numbers come back within 0.024. With nothing planted the all-target count finds -0.003 +- 0.010; with 15 per cent planted 0.146 +- 0.013 (wanted 0.163). Swapped redshifts leave 0.2 per cent of the companions. Moved KiDS positions find nothing (-0.008 +- 0.008). Post hoc, on made-up skies the whole counting way is right to 0.014. **All four checks failed at first and were repaired** (`AMENDMENT_A1.md`, `DEPARTURES.md`).

## Weak points

1. Not blind: the gap, half of (c), and by a slip the input to (d), were known before.
2. (b) rests on two simulations, one tuned to galaxy counts and clustering, one small and coarse.
3. (a) inside 100 kpc hangs on 0.003 of share.
4. KiDS covers 9,650 hosts, and what both sets of images miss is not seen.
5. No second, blind program.

## What would decide it

Whether the orphans are real: a simulation with gas, a box of 300 Mpc or more, and satellites followed to a few per cent of their mass, read with the same rings. TNG300 (IllustrisTNG public release, z = 0.2 group catalogues) is the obvious one; it is not on this disk, its size was not looked up, and nothing was downloaded.

Files: `FROZEN_CRITERIA.md` (dc531fb626), `AMENDMENT_A1.md` and programs (16aba7b369), `DEPARTURES.md`; `wfi5_main.out` (words, rows), `wfi5_kids_real.out`, `wfi5_speeds.out`, `wfi5_true.out`; post hoc `wfi5_after.out`, `wfi5_plain.out`, `wfi5_endtoend.out`, `wfi5_equal_company.out`.

Termination line: WFI5; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
