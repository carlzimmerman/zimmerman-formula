# R7: what if the extra pull is real mass that tips into the disc? (2026-12-21)
**Verdict: on set A the "tipped cloud" describes the clean discs better than every other rule of this lane that has no disc length in it, with the constant and the switch already frozen for the settling rule. It is NOT A THEORY, and it was found by looking at set A: 137 rules scored. Its test on unseen galaxies is lane SHO40.**
Information only; no gate word moves; kappa = 1/2 and 0.02 FITTED; footings (canonical / alt) never pooled. Set A only; written before SHO40 was run.

## The rule
Extra mass inside r: M_c(<r) = [nu(g_s/a0) - 1] M_b(<r), g_s = G M_b(<r)/r^2, the law on the baryons inside r. It is real mass, conserved shell by shell, and it pulls by Newton's law, so it is a true force field (the settling rule is not: R4 found loop work of 0.7 to 1.3 per cent of V^2).
The shell at r is a belt: matter even in sin(latitude) between -s and s. s = 1 is round. s = 1 - w, w = 1/(1 + (t H0/0.02)^2), t = one orbit. Nothing was retuned: 0.02 and w are A13's.
Picture: orbits keep their size and energy; only their planes tip toward the disc, about 2 per cent per orbit.

## Set A: gain in -2 ln L over the round relation (errors from the scatter of the galaxies' own gains; without the three best galaxies)
| | clean | clean inside | beyond | all |
|---|---|---|---|---|
| tipped cloud | **+54 = 2.8 e (+30)** | +22 = 2.6 e (+10) | +16 = 1.6 e (+3) | +162 = 3.6 e (+101) |
| the frozen settling rule | +32 = 2.7 e (+17) | +13 (+6) | +12 (+3) | +64 (+39) |
| tipped cloud, fixed loss per orbit, s = exp(-0.02/(t H0)) | +51 = 3.1 e (+30) | +21 | +14 | +163 |
| one opening s = 0.4 or 0.5 at every radius | +24 = 3.1 e | +13 / +9 | +3 / +9 | +68 / +50 |
| all extra mass in a layer 0.4 r thick | +25 = 3.1 e | +11 | +5 | +57 |
| round shells, nothing tipped | -21 | -21 | +18 | -83 |

- Leftover of the action's disc effect with the tipped cloud in place: +0.02 +- 0.24 clean, +0.03 +- 0.33 inside, -0.15 +- 0.28 beyond.
- Against the settling rule: +23 = 2.2 errors, 37 of 56 galaxies, +12 without the best three.
- Three ways to compute the pull agree (finite volumes, ring sums, a scale-free table: median 0.0012 in ln g). Exception: the innermost point of UGC04483 and of NGC6789, where the tipped cloud gives no inward pull at all. SHO40 sets a floor there; the gain becomes +51.
- 48 + 40 simulated copies of set A (`mocks.out`, `mocks2.out`). If the settling rule is true, the tipped cloud loses to it by 15 (27 to 3); if the tipped cloud is true it wins by 28 (13 to 38). Real: +23. The settling rule's own gain, +32, is also what a true tipped cloud gives it (+33), and more than it earns when it is true itself (+12, 2 to 19).

## Attacks on set A
- Other noise, no gas effects, no mass-to-light gradient, no beams, either a0, no dwarfs, no UGC00731 and CamB, ripples kept: +31 to +63 clean, always above the settling rule (`attack_robust.out`).
- **The clock is not proven.** Same belts with the switch at 4 kpc: +45 (+14 without three). At 2 disc lengths: +28. At a pull or a speed: 0 to -27 (`attack_keys.out`). Drag on lumps (Tremaine and Ostriker eq. 16): -11 to -101.
- The separately written fit of R1: over the round relation +40 = 1.7 e (+12), over the settling rule +18 = 1.1 e (+1). Weaker, same sign. In "inside, up to 65 degrees" it sees no gain over the settling rule (`r1fit_A*.out`).

## Outside rotation curves (nothing fitted, not blind)
- **Milky Way, pull toward the plane, 43 radii** (Bovy and Rix; nine baryon variants, best one quoted): chi2 41.4 / 40.2. Settling rule 57 / 58, action 71 / 79, round relation 97 / 86, best halo of the record 70; above 73.3 is excluded. The best of everything tried on these rows here, on ordinary baryon weights.
- Milky Way speeds: +3.6, +2.5, +1.5 km/s over the round relation at 8, 12, 16 kpc (alt +3.9, +2.8, +1.8). The settling rule lowers them by 8 to 15.
- Pull at the Sun, 1.1 kpc up: 50 to 79 / 52 to 84 Msun/pc^2 over the baryon models, measured 66.4 +- 2.2 (this record's fit to the 43 rows of Bovy & Rix 2013, who print 67; citation corrected 2026-12-22, KTG1). The two middle rows bracket it (60, 70 / 63, 74).
- DiskMass (vertical star speeds, 30 discs), predicted over measured at 1.5 / 2.2 lengths: 1.40 / 1.37 (alt 1.38 / 1.34). Action 1.55, settling 1.45, round cloud 1.3. Every law reads too high; decides nothing.
- Gas thickness, five edge-on galaxies, 43 rings, three readings of the line width: chi2 83 / 53 / 35 (alt 75 / 50 / 37), between the action (42 / 46 / 56) and the round cloud (117 / 68 / 32). The answer hangs on the line width.

## Why it is not a theory
1. The amount of extra mass is put in by hand.
2. What tips the planes by 2 per cent per orbit is not known. Tremaine and Ostriker's drag on streams scales with orbits, but needs streams, varies from galaxy to galaxy and takes spin from the disc (R3).
3. No action. Form B's extra pull is not real mass.
4. Growth, clusters, lensing: not worked out for this rule.

Files: `r7_make.py`, `r7_core.py`, `r7_scan.py`, `r7_attack.py`, `r7_mock2.py`, `r7_solver.py`, `r7_kern.py`, `r7_mw.py`, `r7_mw43.py`, `r7_other.py`, `r7_r1.py`. All scores: `trials_table.out`, `../parts/trials_R7.tsv`.
