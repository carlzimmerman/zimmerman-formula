Before starting I was handed an index and a list of recent commit titles. From them I knew that OLDER discs read lower in crowds (-0.133 +- 0.026, fragile, about half going with line shape and size, an earlier fresh set "silent"). About THESE discs I met, by accident, only the controls of another test (shuffles pass, planted slopes come back at 0.97 to 1.00, motions alone make -0.012). I met no result on them. I opened no closed folder and ran no git command.

# Second program: fresh discs and crowds
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**Answer: crowded discs read lower. q = -0.115 +- 0.018 (canonical), -0.114 +- 0.018 (alt). Attacks made after the fact take away up to half: -0.056 +- 0.019 is left.**

## Counts (LONE in brackets)
one 2,622 (1,714); edge 2,013 (1,367); cf4 674 (481); all 5,309 (3,562). Big galaxies 13,685. Cubes 101.

## Controls, shuffled u only, saved before any real number
- 100 shuffles: every mean is within 2 errors of 0, on both footings, all discs and LONE. PASS.
- Planted -0.10 and +0.10: 0.92 to 0.96 comes back per set, 0.94 joined. PASS. The loss is the pulling in to 3 spreads. q is not corrected for it.
- Shift and share on made-up effects: shift -0.10 comes back -0.100; share +0.10 comes back +0.106; neither leaks into the other by more than 0.01.
- Second route (one matrix with every term): same q to five decimals.

## Main numbers (error = cubes or shuffles, the larger)
| | joined | one | edge | cf4 |
|---|---|---|---|---|
| canonical q | -0.115 +- 0.018 | -0.152 +- 0.033 | -0.088 +- 0.024 | -0.174 +- 0.067 |
| canonical q_lone | -0.105 +- 0.025 | -0.147 +- 0.045 | -0.074 +- 0.036 | -0.128 +- 0.089 |
| canonical q_bare | -0.089 +- 0.018 | -0.105 +- 0.032 | -0.074 +- 0.024 | -0.128 +- 0.062 |
| alt q | -0.114 +- 0.018 | -0.150 +- 0.033 | -0.087 +- 0.024 | -0.173 +- 0.066 |
| alt q_lone | -0.103 +- 0.025 | -0.144 +- 0.044 | -0.074 +- 0.035 | -0.127 +- 0.088 |
| alt q_bare | -0.089 +- 0.018 | -0.104 +- 0.032 | -0.074 +- 0.024 | -0.128 +- 0.062 |

- Shift of all discs: -0.129 +- 0.018 (alt -0.127 +- 0.018). Share of slow discs per unit y: -0.003 +- 0.015 (alt -0.012 +- 0.015). It looks like a shift.
- Weak point: the joined share is mostly the edge set. In one and cf4 the slow group ran to its nearest allowed offset, so there it is not a group of far too slow discs, and those shares disagree (-0.07, +0.13).
- My first run of this fit had its columns in the wrong order and gave no answer. I put them in the tested order. q was not touched.

## Rows (canonical, joined; alt within 0.003)
- W50 -0.141 +- 0.021; the other survey's W20 for set one -0.123 +- 0.047 (listed widths -0.152).
- Without one -0.097; without edge -0.157; without cf4 -0.110. snr 15 up -0.109 +- 0.022.
- D beyond 60 Mpc -0.123 +- 0.022; within -0.095 +- 0.057. Most crowded tenth out -0.113 +- 0.026. WISE star masses -0.114 +- 0.018.
- **Placebos are not clean:** 25 Mpc nearer -0.037 +- 0.017, farther +0.040 +- 0.018 (2.2 errors each, opposite signs).

## Attacks, all after the fact (canonical; change in q)
1. **Distances: strongest single one, about 0.036 of 0.115.** In one and edge the listed D is not cz/70, and the ratio grows with y (0.03 to 0.04 dex per unit y). With that ratio as a term q = -0.079 +- 0.020; with everything at cz/70, -0.084 +- 0.022. If the listed distances are right, this takes away too much. cf4 already uses cz/70 and still reads -0.174 +- 0.067. Distances 10 to 12 per cent too far per unit y would make all of q (5 per cent makes 0.047).
2. The placebos point the same way. Moving the counts along the line of sight, q is lowest 5 Mpc nearer (-0.130) and reverses at +15 to +20 Mpc (+0.07, 3 errors). Made-up discs with infall of 200 km/s taken out twice copy this sign pattern (nearer -0.046, farther +0.046) but make only -0.020 in q. With both placebo counts as terms q hardly moves (-0.108 to -0.103).
3. Random motions, 300 km/s or 150 to 600 rising with crowds: -0.006 and -0.007, no more than their own errors.
4. Size and line shape: 0.026. **With distances as well: q = -0.056 +- 0.019, LONE -0.052 +- 0.026.**
5. Star masses off with place: 0.10 dex heavier per unit y moves q by -0.09, so an error of about 0.13 dex would make all of it. WISE against colour masses shows 0.01 dex or less. An error common to both is not tested.
6. Dust: our own galaxy's dust as a term changes nothing. Less tilted discs read lower (tilt below 65: -0.200 +- 0.042) than edge-on ones (-0.090 +- 0.025), so dust in edge-on discs does not make it.
7. Second galaxy in the beam: 298 discs with a listed neighbour out, -0.116. Wrong partners: within 15 arcsec, -0.135 +- 0.032. Faint neighbours are not in the lists.
8. One big cluster: any one cube out, -0.109 to -0.123. Coma, Virgo, Perseus-Pisces out: -0.107 to -0.116.

## Open choices taken
Listed at the top of `s_lib.py`. Moving each mass for the uneven numbers of discs is left out. Joined weights use the drawn errors, so other draws move the joined q by up to about 0.005.

## Files
`s_lib.py`, `s_counts.py`, `s_controls.py`, `s_mix.py`, `s_main.py`, `s_rows.py`, `s_attack.py`, each with its `.out`; `s_counts.npz`, `s_main.json`.
