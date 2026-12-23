# SYN26, blind repeat: what I got

Second program, written from FROZEN_CRITERIA_SYN26.md alone (with part 2 of the SYN25 page for the galaxies and starts). The numbers were fixed (hash in `parts/numbers_fixed.sha256`) before I opened anything of the main lane. I saw its file names once in a folder listing, after the first runs. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled. Pulls are in dex over the law's for the ordinary matter, mean over the last 1 Gyr.

**In short.** Clocks that never join (B) miss the law with 2 and with 10 clocks, on both footings. Joining only where the energy pays (F) misses too, on both footings and both galaxies. Joining at one rate for all (C) puts the inner halo on the law, but energy has to be supplied, and the outer two radii depend on the draw. S4 is right, also out of round. S5's conclusion is right for all three galaxies, but its first half is wrong as written.

Radii r1 to r8, kpc. Canonical 2e10: [2.0, 3.2, 5.2, 8.3, 13.4, 21.5, 34.6, 55.7]; 1e11: [2.0, 3.5, 6.0, 10.5, 18.2, 31.5, 54.7, 94.9]. Alt 2e10: [2.0, 3.2, 5.0, 8.0, 12.7, 20.2, 32.0, 50.8]; 1e11: [2.0, 3.4, 5.9, 10.1, 17.2, 29.5, 50.5, 86.6].

## 1. T2, way B: n clocks mixed evenly, never joining (2e10, 8 Gyr, alpha 10)

| footing | n | start | r1 | r2 | r3 | r4 | r5 | r6 | r7 | r8 | R1 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical | 2 | A | +0.108 | +0.153 | +0.222 | +0.321 | +0.455 | +0.493 | +0.295 | +0.094 | no |
| canonical | 2 | C | +0.107 | +0.153 | +0.222 | +0.321 | +0.455 | +0.491 | +0.292 | +0.092 | no |
| canonical | 10 | A | +0.585 | +0.735 | +0.915 | +0.882 | +0.689 | +0.494 | +0.296 | +0.095 | no |
| canonical | 10 | C | +0.584 | +0.735 | +0.915 | +0.880 | +0.688 | +0.493 | +0.295 | +0.094 | no |
| alt | 2 | A | +0.121 | +0.168 | +0.239 | +0.339 | +0.472 | +0.485 | +0.291 | +0.095 | no |
| alt | 2 | C | +0.121 | +0.169 | +0.239 | +0.339 | +0.472 | +0.483 | +0.289 | +0.093 | no |
| alt | 10 | A | +0.633 | +0.781 | +0.955 | +0.867 | +0.677 | +0.485 | +0.291 | +0.095 | no |
| alt | 10 | C | +0.633 | +0.781 | +0.955 | +0.866 | +0.676 | +0.484 | +0.290 | +0.094 | no |

- **All eight miss R1.** They end at rest, and the rest state worked out on paper for n clocks gives the same pulls within 0.004 dex (`oc_rest.py`). So S3 is right: the extra pull goes to (n - 1) a0 as the ordinary pull vanishes. Near the edge the numbers for 2 and 10 clocks agree only because all the charge lies further in.
- How much charge of another clock, mixed evenly, a halo at rest may hold before the pull is 0.068 dex too high somewhere: 1.8, 2.9, 3.8 per cent for 1e9, 2e10, 1e11 (0.10 dex: 2.6, 4.2 to 4.3, 5.5), both footings alike. From paper, not from a run.
- Check n = 1: A and C settle, within 0.016 dex. Half the step (n = 2) and twice the shells (n = 10): same.
- **A check that FAILS:** the energy books for n = 10 miss by 30 to 48 per cent. The clocks fall through the middle together at the start, and neither my step nor my softening of 0.02 kpc follows that. The books for n = 1 and 2 close within 0.003 per cent. I use no energies from n = 10. The end state does not hang on it.

## 2. S4: making two clocks into one always costs push energy

**Right, for any shape,** when all charge is positive, the potentials die away far off, and the joined halo has a finite push energy.

My route. U[rho] is the least value of Int w(|D|/a0) a0^2/(4 pi G) over all D with div D = 4 pi G rho; the least one has D/(1 - |D|/a0) curl-free, so it is the action's D. Its first change is dU = Int Xi drho. Build rho_2 up slowly, as t rho_2 with t from 0 to 1. On top of rho_1 the cost is Int dt Int rho_2 Xi[rho_1 + t rho_2]; alone it is Int dt Int rho_2 Xi[t rho_2]. The equation div F(grad Xi) = -4 pi G rho has the comparison property (F grows with the slope), so more charge means a higher Xi everywhere. The first cost is larger at each t. That is S4. The same line gives Xi_b - Xi_a for moving a bit. For the split into n equal clocks w(s) goes as s^2/2 for small s, so n U[rho/n] falls as 1/n.
- The ordinary pull sees only the total charge, so joining costs the same in the total energy.
- If the joined field would pass a0 there is no finite U. S4 then holds in the sense that the cost is without limit.
- **Checked by numbers, not round:** eight random pairs of three-axis clouds in a box. U of the sum over the sum of the U's: 1.21 to 2.36. Xi of the sum is above both everywhere, in all eight. dU over Int rho_2 Xi: 1.0000 to 1.0001. Ten equal clocks have 7 to 9 per cent of the energy of one. A box with walls at zero, not open space.

## 3. S5: can the heat pay for one clock?

**The first half is wrong as written.** At rest on average, 2 K = W + B, with W the self-pull energy and B = Int r g_b dq from the pull of the ordinary matter. So the heat K is more than half of W. It is half only without ordinary matter. **The second half is right:** w(s) >= s^2/2 gives U >= W.

So the heat cannot pay if B < W, and in general it cannot if B < 2U - W. That is not automatic: with little charge for its ordinary matter a halo could pay. For the three galaxies B is 0.12 to 0.33 of W, so **the conclusion stands.** Charge in the shape of the resting halo:

| footing | matter | K, erg | W | U | K/W | U/K |
|---|---|---|---|---|---|---|
| canonical | 1e9 | 6.8e56 | 1.20e57 | 1.25e57 | 0.56 | 1.84 |
| canonical | 2e10 | 3.9e58 | 6.32e58 | 6.74e58 | 0.62 | 1.73 |
| canonical | 1e11 | 3.3e59 | 5.13e59 | 5.55e59 | 0.65 | 1.67 |
| alt | 1e9 | 7.4e56 | 1.31e57 | 1.36e57 | 0.56 | 1.84 |
| alt | 2e10 | 4.3e58 | 6.92e58 | 7.37e58 | 0.61 | 1.73 |
| alt | 1e11 | 3.6e59 | 5.62e59 | 6.07e59 | 0.65 | 1.67 |

- In the shape of an ordinary halo (NFW, scale one eighth of the same edge) the field passes a0 in the middle (1.1 to 2.3 a0), so one clock has no solution there at all. Stretched to the usual outer size, K/W is 0.58 to 0.67 and U/K 1.57 to 1.76.
- Letting the charge move to its rest radii does not save it. The cold rest state with one clock lies above the hot halo without a push by 0.54 to 0.90 of the heat, in every case.

## 4. T4: halos put together by infall (history exp(-0.75 z), 4,000 shells, step 0.1 Myr)

Charges in 1e10 Msun, energies in erg. Net loss: minus means energy had to come from outside. Surplus and supplied: sums over joinings of w^2/2 - Xi where positive and where negative.

| footing | way | matter | r1 | r2 | r3 | r4 | r5 | r6 | r7 | r8 | R1 | joined | inside r8: joined / loose | net loss | surplus at joining | supplied at joining |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical | C | 2e+10 | +0.001 | +0.000 | +0.000 | +0.000 | +0.000 | -0.001 | -0.056 | -0.240 | no | 78 of 78 | 10.5 / 0.0 | -8.8e+58 | 5.4e+57 | 6.5e+58 |
| canonical | C | 1e+11 | -0.001 | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | -0.074 | -0.293 | no | 390 of 390 | 32.2 / 0.0 | -1.4e+60 | 7.8e+58 | 7.9e+59 |
| canonical | F | 2e+10 | +0.002 | +0.006 | +0.013 | +0.030 | +0.052 | +0.101 | +0.167 | +0.281 | no | 64 of 78 | 38.7 / 4.1 | -4.1e+58 | 4.6e+58 | 0.0e+00 |
| canonical | F | 1e+11 | +0.000 | +0.003 | +0.010 | +0.025 | +0.051 | +0.112 | +0.171 | +0.245 | no | 318 of 390 | 117.6 / 26.4 | -6.2e+59 | 5.3e+59 | 0.0e+00 |
| alt | C | 2e+10 | +0.001 | +0.000 | +0.000 | +0.000 | +0.000 | +0.001 | -0.024 | +0.006 | yes | 78 of 78 | 20.9 / 0.0 | -8.4e+58 | 5.5e+57 | 7.3e+58 |
| alt | C | 1e+11 | +0.000 | -0.001 | +0.000 | +0.000 | +0.000 | +0.000 | +0.005 | +0.001 | yes | 390 of 390 | 73.5 / 0.0 | -1.3e+60 | 7.0e+58 | 9.6e+59 |
| alt | F | 2e+10 | +0.002 | +0.006 | +0.014 | +0.031 | +0.060 | +0.104 | +0.166 | +0.266 | no | 67 of 78 | 33.1 / 4.2 | -4.3e+58 | 5.1e+58 | 0.0e+00 |
| alt | F | 1e+11 | +0.001 | +0.002 | +0.006 | +0.018 | +0.041 | +0.082 | +0.168 | +0.263 | no | 320 of 390 | 120.1 / 20.4 | -6.2e+59 | 6.2e+59 | 0.0e+00 |

- **F fails R1 on every row,** by 0.21 to 0.34 dex at the outermost radius (all draws). It is on the law inside about 15 to 25 kpc. A fifth of the charge or less never joins; inside r8 the loose share is 9 to 18 per cent, against about 3 allowed. The loose charge pulls as ordinary matter and squeezes the joined charge.
- **C fails R4 on every row.** The pull is on the law at the inner six radii in every run. The outer two depend on the draw and are not settled by my runs (next table): for 1e11, alt gives +0.00 in one draw and -0.40 in another. So I give no R1 word for C.
- **F's rule as written does not keep the books either.** "On joining the shell takes the joined clock's local speed" gives the clock no recoil, so momentum is not kept, and the net loss comes out negative though every joining had w^2/2 >= Xi. When the clock's shells nearby take the recoil the net loss is positive, and F misses R1 by more (0.37 to 0.40).

| footing | way | matter | what differs | r5 | r6 | r7 | r8 | R1 | joined | net loss, erg |
|---|---|---|---|---|---|---|---|---|---|---|
| canonical | F | 2e+10 | momentum kept | +0.131 | +0.216 | +0.297 | +0.384 | no | 60 of 78 | +8.7e+57 |
| canonical | C | 2e+10 | momentum kept | +0.000 | -0.002 | -0.024 | +0.101 | no | 78 of 78 | -8.7e+58 |
| alt | F | 2e+10 | momentum kept | +0.120 | +0.188 | +0.285 | +0.365 | no | 61 of 78 | +9.0e+57 |
| canonical | F | 1e+11 | momentum kept | +0.122 | +0.215 | +0.320 | +0.402 | no | 292 of 390 | +1.2e+59 |
| canonical | F | 2e+10 | 8000 shells | +0.059 | +0.120 | +0.200 | +0.336 | no | 64 of 78 | -4.1e+58 |
| canonical | F | 2e+10 | 2000 shells | +0.068 | +0.118 | +0.195 | +0.282 | no | 68 of 78 | -4.4e+58 |
| canonical | F | 2e+10 | other draw (5) | +0.053 | +0.089 | +0.121 | +0.210 | no | 67 of 78 | -4.3e+58 |
| canonical | S | 2e+10 | sign turned round | +0.000 | -0.001 | -0.056 | -0.240 | no | 78 of 78 | -8.8e+58 |
| canonical | B | 2e+10 | way B | +0.008 | +0.025 | +0.042 | +0.035 | yes | 1 of 78 | +2.7e+57 |
| canonical | C | 2e+10 | no lining-up after joining | -0.277 | -0.431 | -0.596 | -0.778 | no | 78 of 78 | -1.7e+59 |
| canonical | F | 2e+10 | half the step | +0.052 | +0.092 | +0.154 | +0.280 | no | 65 of 78 | -4.3e+58 |
| canonical | C | 1e+11 | other draw (5) | -0.001 | +0.000 | -0.141 | -0.363 | no | 390 of 390 | -1.5e+60 |
| alt | C | 2e+10 | other draw (5) | -0.001 | +0.000 | +0.004 | +0.014 | yes | 78 of 78 | -8.4e+58 |
| canonical | C | 2e+10 | other draw (7) | +0.000 | +0.002 | +0.013 | -0.040 | yes | 78 of 78 | -8.6e+58 |
| canonical | C | 2e+10 | other draw (5) | +0.000 | +0.000 | +0.000 | -0.013 | yes | 78 of 78 | -8.5e+58 |
| alt | B | 2e+10 | way B | -0.031 | -0.025 | -0.013 | -0.013 | yes | 1 of 78 | +2.9e+57 |
| canonical | B | 1e+11 | way B | +0.120 | +0.127 | +0.134 | +0.129 | no | 4 of 390 | +3.2e+58 |
| alt | B | 1e+11 | way B | +0.105 | +0.119 | +0.138 | +0.136 | no | 4 of 390 | +3.4e+58 |
| alt | C | 1e+11 | other draw (5) | +0.000 | +0.008 | -0.187 | -0.404 | no | 390 of 390 | -1.5e+60 |
| canonical | C | 1e+11 | other draw (7) | +0.000 | -0.002 | -0.158 | -0.379 | no | 390 of 390 | -1.5e+60 |
| canonical | C | 2e+10 | 8000 shells | +0.000 | +0.000 | +0.005 | -0.020 | yes | 78 of 78 | -8.5e+58 |
| alt | F | 1e+11 | other draw (5) | +0.041 | +0.083 | +0.149 | +0.239 | no | 327 of 390 | -6.9e+59 |
| canonical | C | 2e+10 | half the step | +0.000 | -0.003 | -0.049 | -0.232 | no | 78 of 78 | -8.8e+58 |

| check | result |
|---|---|
| energy books within 2 per cent | PASS, worst 0.33 per cent |
| free fall takes the textbook time within 1 per cent | PASS (1.0000) |
| sabotage: S4's sign turned round makes F join everywhere | PASS: every shell joins, the run is the same as C |
| everything joined, no lining-up loss | books close (0.1 per cent); the halo is blown apart |
| half the step, half and twice the shells | half the step for C and the shells for F: same words. For C (canonical, 2e10) twice the shells turn R1 from no to yes. Half the step for F: NOT DONE |

**A thing to watch.** Way B by infall (only the first 1 per cent has a clock, 99 per cent loose) comes within 0.065 dex of the law for 2e10 on both footings, and misses for 1e11 by up to 0.14. A plain loose halo of this mass lies near the law today by chance. So R1 in T4 is not by itself a sign that a clock is at work.

## 5. Readings I chose, and what I left out

1. Joining rate: rho is the density of the joined clock at the place, not of all charge. Where the clock has not reached, nothing joins.
2. The first 1 per cent belongs to the clock from the start, also while it waits.
3. Mass history: the charge inside goes as exp(-0.75 z); the ordinary matter is there from the start and is added to M.
4. Xi uses the whole push of the joined charge, waiting shells of the clock included.
5. Left out: the histories 0.4 and 1.2, 1e9, n = 3, T1, T3, T5, S1, S2, S6. S3 was checked because T2 needs it. Most T4 rows have one or two draws.
6. The push of a shell that holds more than 3 per cent of its clock's inner charge is taken as an exact difference of energies. I put this in after T2 had run, looking for the n = 10 energy fault. It did not mend it.

Programs: `oc_shell.c`, `oc_shell.py`, `oc_rest.py`, `oc_s4.py`, `oc_s5.py`, `oc_fall.py`, `oc_table.py`. Numbers: `parts/`.

## 6. Added after I opened the main lane's departures and numbers (not blind; sections 1 to 5 are unchanged, so the page's own hash fits only the text above this line)

| line of agreement | result |
|---|---|
| T2: same words, pulls within 0.05 dex | agrees: 2e10 with n = 2 within 0.005 dex, all miss. n = 10: the main lane ran 1e9 only, I ran 2e10 only, so the numbers cannot be compared; the word is the same |
| T4 F: same word | agrees on all four rows: misses |
| T4 F: the pulls | the main lane gives the clock the recoil at a joining. My blind rows that do the same (canonical 2e10 and 1e11, alt 2e10) agree within 0.05 dex at all radii (+0.38, +0.40, +0.36 at the outermost; main lane +0.41, +0.41, +0.36). My rows with the rule as I was given it, without recoil, are 0.09 to 0.17 lower there |
| T4 C: energy must be supplied | agrees on all four rows. 2e10: 0.6 to 0.7e59 without recoil and 1.1e59 with it, main lane 0.95e59. 1e11: 0.7 to 1.0e60 and 1.6 to 1.7e60, main lane 1.4e60 |
| T4 C: the law | agrees at the inner six radii. At the outer two, see below |
| S5 | same three energies within about 1 per cent, and the same fault in the wording (their departure 7) |

**C with the recoil** (`parts/T4after.jsonl`, run after I had seen the main lane, apart from the first canonical 2e10 row, which was blind). Pull at the outermost radius: canonical 2e10 +0.101 and -0.040; canonical 1e11 -0.047 and +0.115; alt 2e10 -0.030; alt 1e11 -0.013 and -0.047. Every radius further in is within 0.034. So five of seven meet R1 and two miss by a hair at one radius. The large deficits in my blind table (down to -0.40) came from the missing recoil. The main lane has all four on the law within 0.02. I lean to its word that C meets R1, with an edge that my program does not hold as steadily.

F with the recoil and half the step (canonical 2e10): misses, +0.42 at the outermost radius. F with the recoil, alt 1e11: misses, +0.38 (main lane +0.38).

**One word differs, on a row I ran only beside.** Way B by infall, canonical 2e10: mine stays within 0.065 dex and passes, the main lane's reaches 0.111 and misses. On alt 2e10 both pass (0.064, 0.093). So whether B meets R1 at 2e10 hangs on the draw. B misses at 1e11 in both, and with ready-made mixed clocks everywhere.

**What stands.** B and F miss the law, C needs energy from outside. None of the three ways gives own clocks in my part of the tests.
