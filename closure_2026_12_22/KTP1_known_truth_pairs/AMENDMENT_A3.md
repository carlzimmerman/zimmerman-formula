# KTP1 amendment A3: the time step was too long for close pairs; all worlds are run again

2026-12-22. Committed alone, before any world of the new program was run. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

**What failed.** Check (c), half the time step, with amendment A2's averages over kicks: P moved by up to 0.044 at mu_K 0 (0.02 to 0.05 allowed per ring) and 0.050 at mu_K 2. All worlds of A2 that vote were finished.

**The cause is my program.** Every galaxy moved in steps of 0.02 Gyr. A galaxy that passes another's centre at 500 km/s crosses the softening length, 5 kpc, in 0.01 Gyr. Such steps add false heat. Seen in the worlds without slow fall, nearest and second ring:

| | nearest | second |
|---|---|---|
| exact return (false heat undone on the way back) | 178 | 182 km/s |
| kicked, step 0.02 Gyr, six kicks | 222 | 202 |
| kicked, step 0.01 Gyr, three kicks | 205 | 188 |

So what A1 and A2 say about small galaxies that "forget their start under any disturbance" is at least partly a fault of the step. It is withdrawn until the new program shows how much of it is left.

**The mend.**
1. New program `ktp1_move2.c`: the pull of a pair is split by its comoving distance. Nearer than 600 kpc it is taken every short step, beyond 1,000 kpc every long step, in between smoothly shared. Long step 0.025 Gyr, 40 short steps in it (0.000625 Gyr). Law, masses, softening, reach, history: unchanged.
2. Check (a) is run again at these steps. Check (c) = long **and** short step halved, by A2's line (0.02 or two standard errors per ring). If it fails, both steps are halved for all worlds and the check is made again, until it passes.
3. All worlds are run again; the old ones do not count.
4. Kicks: if the three first twins without slow fall scatter by less than 2 per cent of the speed in every ring (read with the same three mock-sky seeds), main worlds, half step and 10 km/s take three kicks and rows R1 to R5 two. If not, A2's numbers stand (six and three).
5. The comparison stays the twin with a kick of 1 km/s (A1). P against the exact return is reported, and marks the word as before.
6. R4 looks for merging pairs at every short step, not every long one.
7. Rows, score, lines, words, [FRAGILE] marks: unchanged. Without vote only mu_K 3.5 of the main world; 6.3 and R6 are left out for time and named as missing.

**Seen before writing this:** check (c), the mean speeds and P of the main, half-step and 10 km/s worlds of the old batch at mu_K 0 and 2, canonical. Halving the step made P smaller in the inner rings, that is, a stronger slow fall. **Not seen:** no score, no word, no comparison with the real pairs. The false-alarm samples of the old worlds were made but not read; they are thrown away. The blind program's report exists and has not been opened.

KTP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
