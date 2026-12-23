# SBL1 blind second program: SIMBA BENDS TOO MUCH, FRAGILE

2026-12-22. Written from FROZEN_CRITERIA.md (b3c9d151ef) alone; nothing else in the lane folder was read. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled. "Cold" means cold dark energy, never a particle.

FRAGILE because one counted row, r9 (Simba's star masses 0.1 dex higher), gives CANNOT TELL.

| | a_c 10.6 to 10.9 | 10.9 to 11.2 | 11.2 to 11.7 | f | chi-square for 3 | chance | word |
|---|---|---|---|---|---|---|---|
| **S**, star masses as they come | 0.67 | 0.73 | 0.81 | **0.736 +- 0.059** | 20.2 | 1.5e-4 | **TOO MUCH** |
| **N**, matched by number | 0.85 | 0.87 | 0.70 | 0.805 +- 0.063 | 18.1 | 4.2e-4 | TOO MUCH |

Own errors on S 0.074, 0.049, 0.034; the box adds 0.009, 0.009, 0.021. **N stands on the edge:** f + 3 errors is 0.994 and the line is 1.

| | light | middle | heavy |
|---|---|---|---|
| lone Simba galaxies, S (different ones / per draw and line of sight) | 1,208 / 686 | 622 / 380 | 245 / 172 |
| the same, N | 1,884 / 962 | 1,030 / 600 | 320 / 219 |
| log of mean virial mass at equal star mass, S | 12.50 | 12.88 | 13.33 |
| the same, N | 12.32 | 12.73 | 13.48 |
| the same, UniverseMachine | 12.46 | 12.87 | 13.60 |
| Simba's signal (S) over UniverseMachine's | 1.03 | 0.96 | 0.71 |

Simba's halos weigh the same as UniverseMachine's in the two lower classes. Only its heavy galaxies sit in lighter halos, and on S it is not enough.

## Rows, each on S

| row | a_c | f | chance | word |
|---|---|---|---|---|
| r1 KiDS alone | 0.60 0.77 0.85 | 0.740 +- 0.065 | 7e-4 | TOO MUCH |
| r2 DECADE alone | 0.78 0.67 0.73 | 0.727 +- 0.071 | 2e-4 | TOO MUCH |
| r3 no ring inside 95 kpc | 0.61 0.73 0.82 | 0.718 +- 0.061 | 7e-5 | TOO MUCH |
| r4 published concentration | 0.61 0.63 0.67 | 0.636 +- 0.058 | 9e-9 | TOO MUCH |
| r5 all bound matter | 0.59 0.65 0.72 | 0.653 +- 0.057 | 5e-8 | TOO MUCH |
| r6 lone by 0.5 dex | 0.66 0.67 0.74 | 0.690 +- 0.063 | 2e-5 | TOO MUCH |
| r7 blurred by 0.1 dex | 0.67 0.78 0.84 | 0.762 +- 0.060 | 1e-3 | TOO MUCH |
| r8 all rings to 1 Mpc | 0.62 0.69 0.83 | 0.713 +- 0.056 | 2e-6 | TOO MUCH |
| **r9 star masses +0.1 dex** | 0.75 0.87 0.94 | 0.855 +- 0.062 | 0.084 | **CANNOT TELL** |
| r10 star masses -0.1 dex | 0.57 0.63 0.67 | 0.623 +- 0.057 | 1e-9 | TOO MUCH |

r6 is indirect: WFI7 lists only the a_c of those lenses, so the signal was rebuilt with UniverseMachine's own change in this program.

**Beside the word, no vote.** The law on plain stars, best of 1.15 to 2 star masses per listed one, in WFI7's units: chi-square 8.4 at 1.95 (canonical), 8.7 at 1.65 (alt); WFI7 gives 8.3 and 8.5. In Simba's units 10.9 at 2.00 and 11.1 at 1.85. The law has one free number here and Simba has none, so this is not a fair contest. Red and blue apart (Simba split at a star formation of 1e-11 per year and star mass): red 0.70, 0.69, 0.82 (+- 0.08, 0.04, 0.04), blue 0.56, 0.79, 0.63 (+- 0.13, 0.10, 0.12; only 40 heavy blue galaxies).

## Controls
1. WFI7's six a_c come back exactly. PASS.
2. Single halos: NFW against the known formula within 0.4 per cent; the whole chain, masses to signal, within 0.8 per cent for two halos. PASS.
3. Counts: Simba has 0.6 of DESI's galaxies above 10.6 and 2 and 8 times DESI's above 11.5 and 11.7. Centrals of 10^11 star masses have mean M200c 10^12.82. The published values in `s2_controls.out` are from memory and were not looked up.
4. MUTATE: heavy over light in dark signal falls from 2.54 to 0.96; the program exits 1. PASS.
5. **Halo profile against the halo's own masses:** fitted to M200c and M2500c, it foretells M500c 1 to 2 per cent too high, spread 0.02 to 0.03 dex, from 10^11.5 up. The three-point fit gives M200c, M500c and M2500c within 1.4 per cent, and the mass inside the half-mass radius within 1 per cent.
6. UniverseMachine through this program over WFI7's own signal: 0.995, 0.999, 0.991. A second hand gets the same simulated signal.

## Main choices (all in CHOICES.md, written first)
Lengths and halo masses brought to H0 70, star masses not (f 0.739 if Simba stays at its own H0). Skies joined ring by ring. An empty star-mass bin hands its weight to the nearest filled one. A satellite that passes as lone gets 0.3 of a typical halo besides its host's (f 0.756 with none, 0.712 with a whole one). None of these changes the word.

Changed after a first look at the controls, before the count: the tables of off-axis halos were made finer, because one point was off by 1.2 per cent of the largest value.

## Biggest doubt
**The star-mass scale.** The word hangs on Simba's and DESI's star masses meaning the same thing to better than 0.1 dex, and that is not known: the catalogue counts all stars bound into a galaxy, DESI fits the light it sees. A shift of +0.1 dex ends in CANNOT TELL. It does not end in HOLDS, since f stays 2.3 errors below 1. N, which does without that scale, gives the same word by a hair, and it carries over the sky area of 2720.

Second: every number leans on WFI7's measured light, which is low against one other simulation too. A common fault of the shear beyond the 4 per cent allowed here would move Simba and UniverseMachine alike.

## Not done
No particles were read: the halos are smooth round fits to the catalogue's masses, and gas outside them is left out. Neighbours are halos only. Published numbers for control 3 were not looked up. Rows on N were not run.

Files: `s2_lib.py`, `s2_controls.py`, `s2_count.py`; `s2_controls.out`, `s2_mutate.out`, `s2_count.out`, `s2_rows.out`, `s2_um.out`.

Termination line: SBL1 second program; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
