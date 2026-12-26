# SMD2: does the lag of gas-rich discs outlive a mending of WALLABY's distances?

Frozen and committed on 26 December 2026, with tables and programs, before any speed is read on the mended distances. Carl asked for the mending and the rerun. **This is a correction, not a fresh reading:** the same discs were read by SMD1, and its page said no rerun. A fault in the data is the reason for this one. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L\* are FITTED. Footings canonical / alt, never pooled.

## The fault
SMD1 took WALLABY's listed distances: speed seen from the Sun over 70, nothing taken off for the motion of the Local Group. The law's speed goes with the square root of the distance, so a disc set too far looks too slow.

## The mended distances (`smd2_table.py`, `smd2_distances.csv`); no speed of any disc was used
Six ways of turning a redshift into a distance were set against galaxies near these fields whose distances come from stars or supernovae (Cosmicflows-4; line-width and fundamental-plane distances left out, as they lean on speeds). Within 20 degrees: 107 groups, 65 of them below 2,000 km/s (`smd2_contest.out`, `smd2_contest2.out`).

| way | root mean square miss below 2,000 km/s, dex | lean there |
|---|---|---|
| from the Sun (used so far) | 0.154 | -0.088: near discs set too far |
| **frame of the Local Group** | **0.134, the least** | +0.012 |
| microwave background | 0.202 | -0.135 |
| Mould and others' infall | 0.173 | +0.029 |
| 2M++ streams (SND2's map), two spreads | 0.149, 0.153 | -0.033, +0.067 |

**Rule:** a disc's own measured distance if good to 0.30 mag (of SMD1's discs only KK 176: 7.11 Mpc); else speed in the frame of the Local Group over 68.4, the scale the judges give. Error 0.28 below 2,000 km/s, 0.14 beyond, 0.05 where measured. The choice is not sharp: in the northern field, and among the red giants alone, the Sun's frame does as well or better. So two other ways are counted below.

Masses go as the distance squared, lengths and the squared speeds asked for as the distance. Worked out anew it is the same to 0.003 dex in speed (`smd2_check.out`).

## The reading
SMD1's program, line, made-up skies, cuts and words, unchanged, on the mended table. UGCA 320, read before, is out.

| | discs now | before |
|---|---|---|
| **Q1**, 10^8 to 5 x 10^9 suns | 67 | 64 |
| **Q2**, all masses: the main question | 93 | 94 |
| **J**, small discs with those read before (the ring store's WALLABY discs mended too) | 217 | 211 |

**Words**, for each and for each footing, as in SMD1: LAG SHOWS (2 errors or more below the law, within 2 of the lag, -0.045), LAG ABSENT (2 or more above the lag, within 2 of the law), CANNOT TELL (within 2 of both), NEITHER. SMD1 had no name for a slope 2 errors or more below both; here it is **STEEPER THAN THE LAG** and counts as a lag seen.

**FRAGILE** if a counted way changes the word: SMD1's 13, and five more: distances by the infall model; by the 2M++ streams; by speed alone with no measured distance; measured distances in the other surveys too (22 discs, `smd2_others.csv`; they move both ways); the same discs as before.

**What each word of Q2 would do.** LAG SHOWS or STEEPER: the lag outlives the mending. CANNOT TELL: SMD1's word for new discs falls, and the new discs no longer show the lag by themselves. LAG ABSENT: the fault made it. SMD2's words replace SMD1's for these discs in every case. No word proves or refutes a theory.

**Second program.** SMD1's blind second program, with the distances mended again by another hand from this page and the public tables, before it is told this reading. If the two differ on a word, both are given and it is not used.

## Known before
- The size of each disc's shift, and the shifts and gas shares of the nearest ones, were seen (SMD1's addendum). SMD1's slopes and errors are known. The new slope is not.
- **The wrong distances by themselves make almost no lag:** with the law true and made-up speeds, SMD1's distances read -0.001 (`smd2_check.out`). So a small change is expected.
- **KK 176, one of the slowest gas-rich discs, falls just under 10^8 suns at its true distance and leaves Q1 and Q2.** That helps the law. The way "same discs as before" keeps it.
- A distance from red giants can be had only for a disc that is truly near. So the two discs named in SMD1's addendum (both 40 per cent nearer than listed) are not typical of the others.
- What it can do (`smd2_power_*.out`): Q2 tells law from lag about half the time, Q1 about one time in five, J about seven in ten.

Guess, written first, Q2: LAG SHOWS 0.60, CANNOT TELL 0.37, STEEPER 0.02, LAG ABSENT 0.01.

One reading. The other lanes that used WALLABY's distances are looked at apart from this. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
