# MFG2 departures and choices made after the criteria, all before any sealed column was opened

2026-12-22. Information only: adopts nothing. kappa = 1/2 is FITTED.

- **D1, settings of the friction formula.** Taken from MFG1's `mfg_calibration.json` as it stood when the orbits were started: L factor 0.77 and slower settling inside 0.8 Re (m/M)^0.2 (friction times 0.23); H 1.07; S 1.50 with the same settling.
  S had 1.10 and no settling when the criteria were written; MFG1 raised it after three dwarf runs (its D1). E uses L's settings with E's own pull. For Sersic 0.6 the settling radius is 1.2 instead of 0.8 (L, E, S).
- **D2, Sersic index above 1.1: 39 of the 59 galaxies, 8 of the 19 light ones.** No wake run exists there. The settling radius 0.8 Re is carried over unchanged. Because it touches so many, one variation was added before opening: the settling radius is
  halved in these galaxies (L, E, S; "half"). It counts for FRAGILE like the others.
- **D3, orbits on the graphics chip.** MFG1's `march` (single precision), and the same steps with clusters that pull on each other (`march_pair`); both checked here against the compiled code: `mfg2_orbits_check.out`. The start radii are spread
  evenly instead of drawn at random: less chance noise, and no bias (4,000 orbits of each kind agree: 0.73 and 0.71 kpc against 0.75 and 0.70). Each galaxy, start size and cluster mass has draws of its own, the same ones in every world.
- **D4, starts and cluster masses.** Two start sizes were added, 0.35 and 9 effective radii, so that the whole allowed range of the start rule is computed. Cluster masses run from 8.5e4 to 2.3e6 Msun, not 1.2e5 to 3e6: friction x 0.67 and x 1.5 are read off at
  0.67 and 1.5 times the cluster's mass, and heavier clusters carry less than 0.3 per cent of the weight. 112 orbits for each start and mass (64 in the variations with other masses, a cut halo or a halved settling radius).
- **D5, two late moments** of each orbit (9 and 10 billion years; 7 and 8 for the younger variation) instead of one, to lower the noise.
- **D6, 300 made-up samples** instead of 1,000 for a world's own word in the variations; the main words use 1,000.
- **D7, clusters beyond the tidal radius taken out:** where no cluster is left at a wide start, the radius of the widest start that still has clusters is kept.
- **D8, two loops in C** (`mfg2_fast.c`): the emulated radius and the fit of the start rule. They repeat the Python versions to 1e-5 in ln radius and to 1e-4 in -2 ln L (`mfg2_fast.py`, and 80 fits).
- **D9, clusters that end at no distance at all.** MFG1 found that its comparison lost clusters whose end distance is 0. Checked here before opening (`mfg2_check_zero.py`): 2 to 11 per cent of the end distances lie below 3 pc, all are kept, and putting them at 0, at 1 pc
  or at 0.02 effective radii changes an emulated radius by at most 0.7 per cent. No number changes.
- **D10, the row "clusters pull on each other" follows later** (21:29 on 22 December). It is one of the variations of section 5 and counts only for FRAGILE. Its orbits are still running, with the program and the random numbers committed in cd3c71a4c0. The sealed columns are
  opened before it is done. The words program now says so instead of printing a row. When the orbits are done the whole words program is run again; every other row must come out the same.
- **D11, what was known at the opening.** At about 21:29, after the programs were committed (cd3c71a4c0) and before the opening, MFG1's result became known here: L, H and S all hold, L against H cannot be told, S ahead by 10 to 13 but fragile. No choice was made after that.
- **D12, a slip of the program, found and put right after the opening.** The criteria apply "clusters that arrive stay separate sources" to worlds L and E only; the committed program applied it to all four. The first output is kept as it came
  (`mfg2_words_first.out`; its alt half stops early because the radius file was written again while it was being read; home paths in the error lines were cut). The final output follows the criteria and prints the old reading too, as information. No main word depends on it.
- **D13, added after the opening, information only:** four times as many orbits in the forecasts (`mfg2_noise.py`), because the variations with 64 orbits looked noisier than the main case; a movable halo with friction 1.7, 2.4 and 4 times H's
  (`mfg2_action_row.py`), run at that friction instead of read off, so that no cluster falls off the grid; the list of the galaxies that weigh most. None of them changes a graded word.
- **D14, the last pair blocks (alt)** were stepped with the compiled code instead of the graphics chip (`COMPILED=1`), with the same starts and masses.
- **D15, words withdrawn after review.** The second hand (`second_hand/REVIEW.md`) found that the program takes the published radii at face value, while the paper's fit reads wide systems as too narrow. A third check with its own copy of that fit (`mfg2_squeeze_check.py`, 300 samples a case; its line of 0.05 was
  written before the first run) confirms the direction, with a smaller size. By that line L against H is CANNOT TELL on both footings and E is not STRAINED. The words of the frozen rules stay in the table beside the ones that stand.
