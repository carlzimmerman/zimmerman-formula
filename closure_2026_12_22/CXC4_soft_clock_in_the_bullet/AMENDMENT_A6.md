# CXC4, amendment A6: how fast must the two halves start? And the stiffest settings at wide passes. No vote

2026-12-23, 06:02 EST, committed before any run of its list. Information only; adopts nothing; changes no gate word.

**Why.** Seen from the side, a clock with 8 per Mpc gets through the Bullet's scene at 2,700 km/s (misfit 12.1 and 11.2 here, 10.2 in the blind program). At 10 per Mpc the blind program reads WINDOW from above as well. The page prints one more number for every run and never weighed it: the speed at which the two halves start, 2 Mpc apart. A clock loses speed in the crash; to come out at the speed seen, it has to go in much faster than a fall can bring it.

**Known before this page (after the fact, `cxc4_start.py read` on the runs there are):**

| | started at, km/s | a fall gives at most | missing 10 Mpc out |
|---|---|---|---|
| crossing streams (the control), halo 0.5 Mpc | 3,139 and 3,244 | 2,969 to 2,983 | 1,017 and 1,276 |
| 8 per Mpc, 300 kpc off, 2,700 km/s (blind / here) | 5,101 / 5,261 | 2,622 / 2,703 | 4,376 / 4,513 |
| 10 per Mpc, 300 kpc off, blind | 5,019 / 5,140 | 2,598 / 2,693 | 4,295 / 4,378 |
| form B's own clock, 0.35 Mpc, 600 kpc off, seen from above | 3,522 | 2,676 | 2,290 |

- **A fall gives at most:** the two halves at rest 10 Mpc apart, all matter pulling as Newton has it, and on top the law's extra pull of twice their gas, taken as one point. An upper bound: no expansion, no loss.
- **Missing:** the speed towards each other that the halves must have had 10 Mpc apart already, by energy.
- **What the sky offers** (`cxc4_start_pairs.out`; the simulated sky on disk, clusters above 1e14 with a partner above 2e13): at 8 to 12 Mpc 463 pairs move apart by 376 km/s on average, scatter 324; the fastest approach is 894 km/s. At 1.5 to 2.5 Mpc the fastest is 1,317.

**The number.** (missing / 1,000 km/s) squared is added to the misfit: five numbers instead of four. The spread of 1,000 km/s is three times the simulated one and starts from rest instead of from a receding pair. SHUT stays 5 errors, which is 37.1 for five numbers. So counted, 8 and 10 per Mpc at 300 kpc stand at 27 to 32, which is 4.0 to 4.5 errors, where the misfit alone says 1.8 to 2.4. The control stands at 3.2 and 5.0.

**What is missing, and the runs.** At a wide pass a small halo loses less and may start slower. Form B's own clock with 0.35 Mpc shows it: 600 kpc off, start 3,522, total 16.0 (2.7 errors). The soft clock was never run that wide at its stiff settings.

- Theta 0.5, 8 per Mpc, 450 and 600 kpc off at the start, from above and from the side; 10 per Mpc, 600 kpc off, from above; 2,700 km/s, each footing with its own a0: 10 cases (`cxc4_start.py run`). Collision, search, views and misfit unchanged.
- Two single collisions at 8 per Mpc, 300 kpc off, started at 3,130 km/s (what the control needs) and at 4,000 km/s (`stop`): do the galaxies get 721 kpc apart at all?

**What it may change.** No word of the page. The closing page's count without lone pairs may print a second column with this number, always with the spread it assumes, and never instead of the first.

**Expected, written now:** at 600 kpc from above WINDOW by the misfit, start about 3,600 km/s, with the start 14 to 20 (2.4 to 3.2 errors); from the side no scene or CANNOT TELL, because the gas does not lag enough. Started at 3,130 km/s the halves stop short of 721 kpc.

**What it cannot say.** It cannot shut the clock by itself. It leans on the reading that streams of the clock merge into one speed and lose energy, on masses that end at the clock's edge, and on a spread that no measurement of such pairs in form B gives.

Termination line: CXC4 A6; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
