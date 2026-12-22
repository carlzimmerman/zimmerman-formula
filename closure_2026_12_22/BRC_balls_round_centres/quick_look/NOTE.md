# Quick look at "balls round the centre"
2026-12-22. One program family, one author, not blind, not reviewed, no freeze. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Canonical / alt, never pooled.

## The short version
- An energy can hold "the stronger pull wins" at each radius and still know no pull from outside. Joined with counted halos it passes SPARC's scatter line on both footings. So do the same halos with no law (0.0589).
- **A law on ordinary matter that reaches far enough for the lenses is ruled out by the straight discs. One that lets go early enough for the discs does nothing for the lenses.**
- A second term, which far out reads 5 per cent of all matter and pulls all matter alike, gives the best lens scores of the search with halos in place. The main lens row still fails.

## 1. Deciding per window size does not work (`ptp.py`)
SYN20's one-term-per-peak law, with "stronger wins" decided at each blur size, misses the hand rule max(law, Newton of all) by up to +0.19 dex (6e10 Msun, 200 kpc, alt). Soft windows mix radii. Sharp balls do not: each radius is decided alone.

## 2. Rotation curves (`ball.py`, `var.py`, `var2.py`; line 0.0660, tilt line 0.15)
| | rms | tilt |
|---|---|---|
| T1 with halos, X = 100, lone-body law restored | **0.0624 / 0.0614** | **+0.28 +- 0.12 / +0.08 +- 0.11** |
| T1 without halos, the same | 0.0671 / 0.0628 | +0.08 / -0.03 |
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

## 5. A far law on all matter (`lens2.py`)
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

So X = 10 serves Li et al. and the Local Group together, 1.7 errors from its edge, and gives up most of the gain on KRR. **X = 10 is not adopted:** the frozen X = 1 stays the lanes' setting, and this table was made after the freeze.
- Treated as one lump with all its mass inside; the real pair is not that. Known answer: Newton with 1.9e12 gives 0.971 here, 0.96 in print.
