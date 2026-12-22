# Quick look at "balls round the centre"
2026-12-22. One program family, one author, not blind, not reviewed, no freeze. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Canonical / alt, never pooled.

> **CORRECTED three times the same afternoon** (`lens3.py`, `reach2.py`, `surround.py`; section 8). Quote lane BRC4's numbers for the lenses, not these.
> 1. **"The best lens scores of the search with halos in place" is wrong.** The first program left out the push that comes from the centre factor D, used D of a bare point and took today's cosmic mean at z 0.3. With that in, sigma 0.05 gives **KRR 198 / 203, not 133 / 119** (BRC4, with better halo shells: 215 / 231). The hand rule of NWT31 (146 / 123) stays better.
> 2. A first correction said 250 / 250. That was wrong too: it took the cosmic mean out of balls that had never been filled with it. BRC4 found this.
> 3. **"X = 10 serves Li et al. and the Local Group together" is wrong.** At X = 10 Li et al. read 48.9 / 45.0 and fail.
> 4. **The pass on Li et al. holds only for lenses with nothing around them.** T2 reads all matter in the ball. With simulated neighbours counted, Li et al. go from 19.7 / 23.5 to 179 / 261, against 56.4 with no law. BRC4 found this with its own program (299 / 422, softer halo edge).

## The short version
- An energy can hold "the stronger pull wins" at each radius and still know no pull from outside. Joined with counted halos it passes SPARC's scatter line on both footings. So do the same halos with no law (0.0589).
- **A law on ordinary matter that reaches far enough for the lenses is ruled out by the straight discs. One that lets go early enough for the discs does nothing for the lenses.**
- A second term, which far out reads 5 per cent of all matter and pulls all matter alike, passes Li et al. at a fitted sigma. The main lens row fails by far (corrected, see above).

## 1. Deciding per window size does not work (`ptp.py`)
SYN20's one-term-per-peak law, with "stronger wins" decided at each blur size, misses the hand rule max(law, Newton of all) by up to +0.19 dex (6e10 Msun, 200 kpc, alt). Soft windows mix radii. Sharp balls do not: each radius is decided alone.

## 2. Rotation curves (`ball.py`, `var.py`, `var2.py`; line 0.0660, tilt line 0.15)
| | rms | tilt |
|---|---|---|
| T1 with halos, X = 100, lone-body law restored | **0.0624 / 0.0614** | **+0.28 +- 0.12 / +0.08 +- 0.11** |
| T1 without halos, the same (corrected, see below) | 0.0651 / 0.0613 | +0.06 / -0.06 |
| T1 without a centre factor, no halos | 0.0544 / 0.0520 | +0.05 / -0.03 |
| hand rule, "stronger wins" | 0.0608 / 0.0601 | +0.04 / -0.02 |
| the round law | 0.0541 / 0.0537 | +0.02 / -0.02 |

- The centre factor costs about 0.01. The canonical tilt misses its line. Median U is 0.44 to 0.55 on alt; the grader also wants 0.50 to 0.80, which the round law misses there too.
- Seen before the choice was made: det^1 and s = r^2/5 give 0.0638 / 0.0632 with halos and 0.0748 / 0.0713 without.

## 3. The Sun (`sun.py`)
Extra pull toward the disc at 1.1 kpc: 7.2 / 8.2 Msun/pc^2 alone, 1.4 / 2.2 beside a halo (det^1/2, s = r^2/3). The halo's own pull comes on top and is not computed here.

## 4. The bind (`discs2.py`, `lens.py`)
T1 lets go where the ordinary matter in its window falls to X times the cosmic mean. Lines: KRR 73.68, Li et al. 30.58.

| X | KRR | Li et al. | 3,968 discs, kindest live halo: 0.55 is this many errors away |
|---|---|---|---|
| 1 | 201 / 175 | **25.2 / 19.4** | **7.0 / 7.9: ruled out** |
| 10 | 326 / 307 | 62.4 / 54.8 | 3.7 / 4.1: strained |
| 100 | 409 / 402 | 95.4 / 93.3 | 0.9 / 1.2: no power |
| halos alone | 433 / 433 | 101.7 / 101.7 | no push |

Stars feel the neighbour's extra pull and their own halo does not. That is what SYN14 rules out.

## 5. A far law on all matter (`lens2.py`; KRR values too low, see section 8)
Everything feels max(N, law(sigma N)), N = Newton's pull of all matter. Stars and halo then feel the same pull, so a neighbour does not shove the disc against its halo (argued, not computed). T1 at X = 100 stays on inside.

| sigma | KRR | Li et al. |
|---|---|---|
| 0.03 | 201 / 172 | 30.1 / 24.0 |
| **0.05** | **133 / 119** | **22.9 / 28.9** |
| 0.08 | 166 / 271 | 65.5 / 120.5 |
| 0.156, the cosmic share of ordinary matter | 1093 / 1711 | 479 / 739 |

- NWT31's hand rule has 146 / 123 and 26.2 / 29.2.
- **sigma is fitted here.** The cosmic share, the one value that would cost no new number, fails by far.
- With T1 switched off the lenses hardly change (135 / 121 and 23.2 / 29.3). So on these rows the galaxy law itself is not what helps.
- `lens2.py` takes the larger of the two extra pulls. The energy in `../FROZEN_CRITERIA.md` adds them.

## Not done
Two galaxies close together, peaks that merge, growth, star clusters, X-COP, groups, G13a, relativity. T2 makes matter fall faster onto halos from outside; whether the counted halos survive that is BRC5's question.

`cache.py` first (writes `rings.pkl`, not committed), then the rest.

# Added the same afternoon: two rows no lane covers
Same standing as above: one author, unreviewed, not blind.

## 6. Halo shapes of red galaxies (`shape.py`)
Euclid: the matter is stretched by 0.146 +- 0.015 of the starlight's stretch. The window laws fell short here.
- T1 and T2 pull toward the centre, so their share of the signal is round. The counted halo carries the stretch: 0.195 for simulated halos matched to real red galaxies (0.285 raw).
- **Result: 0.172 of the measured signal on both footings, 1.7 errors too much.** With 1.7 times the stars 0.239, 6 errors too much. With the raw 0.285, 0.251.
- **The same halos with no law give the same numbers.** At 43 and 100 kpc/h the halo makes 0.85 and 0.94 of the matter signal, T2 about nothing. The row does not count against the energy, nor for it.
- Left out: the stars' own stretch and the push that comes from D.

## 7. The Local Group's edge (`edge.py`, `edge2.py`, `reach.py`)
Galaxies about 0.93 +- 0.12 Mpc away stand still between infall and expansion (record: CFG1 A08; 0.05 dex method error beside it). T2 acts there.

| mass of Milky Way plus Andromeda, Msun | Newton | T2, sigma 0.05, X = 1 |
|---|---|---|
| 2e12 | 0.99 Mpc | 1.36 / 1.38 |
| 3e12 | 1.13 | 1.54 / 1.56 |
| 6.2e12, the halo count these lanes use | 1.44 | 1.91 / 1.95 |

- **At X = 1 T2 is strained:** 3.6 / 3.8 errors for 2e12, 2.7 / 2.8 with the method error added. Two errors allow at most 1.5e12 / 1.4e12.
- **The counted halos are strained here without any law** (4.3 errors, 3.1 with the method error). CFG23 had found the same for standard halos beside KiDS.
- **Letting go sooner helps.** sigma 0.05, canonical / alt:

| T2 lets go at | KRR (73.68) | Li et al. (30.58) | edge for 2e12 |
|---|---|---|---|
| 1 times the mean | 133 / 119 | 22.9 / 28.9 | 1.36 / 1.38 |
| 3 | 154 / 134 | 18.8 / 18.9 | 1.25 / 1.27 |
| **10** | 212 / 188 | **27.5 / 21.8** | **1.13 / 1.14** |
| 30 | 280 / 256 | 49.3 / 42.1 | 1.05 / 1.05 |

**This table is superseded by section 8.** Its reading, that X = 10 serves Li et al. and the Local Group together, is withdrawn. X = 10 was never adopted.
- Treated as one lump with all its mass inside; the real pair is not that. Known answer: Newton with 1.9e12 gives 0.971 here, 0.96 in print.

## 8. The same rows with nothing left out (`lens3.py`, `reach2.py`, `surround.py`)
H2 solved for a lone body, D of the point plus its halo, the push that comes from D, the mean at the lens, T2 in the halo's answer. T2 alone (T1 hardly moves these rows). Halos end at R200, nothing around them. Sigma 0.05, canonical / alt:

| T2 lets go at | KRR (73.68) | Li et al. (30.58) | Local Group's edge for 2e12 Msun (0.93 +- 0.12) |
|---|---|---|---|
| **1 times the mean, as frozen** | **198 / 203** | **19.7 / 23.5, pass** | **1.30 / 1.32** |
| 3 | 240 / 240 | 26.5 / 24.9, pass | 1.20 / 1.22 |
| 10 | 308 / 306 | 48.9 / 45.0 | 1.10 / 1.11 |
| 30 | 366 / 364 | 72.8 / 69.7 | 1.03 / 1.03 |

- **No row passes Li et al. and lies within two errors of the edge.** At X = 1 the edge is 3.1 / 3.3 errors out (2.3 / 2.4 with the method error), at X = 3 2.3 / 2.4 (1.7 / 1.8). X = 3 is the nearest.
- **Neighbours undo the pass on Li et al.** (`surround.py`, X = 1, the record's simulated surroundings of isolated galaxies put in the balls):

| share of the surroundings | none | a quarter | all |
|---|---|---|---|
| no law | 101.7 | 86.7 | 56.4 |
| sigma 0.05 | 19.7 / 23.5 | 32.1 / 50.7 | **179 / 261** |
| sigma 0.02 | 47.5 / 39.3 | 31.1 / 25.1 | 35.0 / 43.6 |

- Taken one by one (KRR, X = 1): without the push 183 / 158, with D of a bare point 209 / 223, without T2 in the halo's answer 189 / 179, none of the three 177 / 154.
- sigma 0.08 is worse on KRR at every X and passes Li et al. nowhere.
- Controls: a lone body gets the law back to 0.04 per cent; the edge program returns Newton's 0.99 and, with the push off, `edge.py`'s 1.359 / 1.382 to 0.1 per cent. That second control failed four times before it passed. It uncovered a unit slip, a mean not subtracted, too coarse a table, and a centre factor that counted the whole mass where `edge.py` counts the excess. In the edge program the ball holds all matter, so the mean is taken out; a lens's counted halo is an excess already, so there it is not.
- **The edge depends on that last choice.** With the whole mass in the centre factor, T2 acts on the early, nearly even universe and the edge is not fixed by this program. A lump with all its mass at a point cannot settle it; lane BRC5 follows the growth itself.
- BRC4 has 215.6 / 229.7 and 23.3 / 30.7 for T2 alone. Part of the gap is the halo shells: this program uses BLW6's, which are about 3 per cent light.

## 9. A wrong sign, found by lane BRC2 (corrected 12-22)
In `var2.py` one part of the push from D, the 3(1 - f) part that says how far the centre stands out from the mean, had the wrong sign. Worked out again by hand and turned; `var2.out` is the new run.
- T1 without halos: 0.0651 / 0.0613 with tilt +0.06 / -0.06, not 0.0671 / 0.0628. BRC2 has 0.0650 / 0.0613 with its own program. So on canonical this row passes the scatter line, where it had failed.
- With halos the scores move by at most 0.0001: 0.0623 / 0.0614, tilt +0.27 / +0.07. No other program here holds this formula with the wrong sign (`lens3.py` has it right).
- At the Sun (section 3) `sun.py` leaves the push from D out: BRC2 finds 0.6 to 1.0 / 1.1 to 1.7 Msun/pc^2 from T1 beside a halo, not 1.4 / 2.2.
