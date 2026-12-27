# WBM30 result: the too fast pairs do bend, about as often as our reading believes (FRAGILE)

2026-12-27. Rules first (329763c04c), programs before the reading (300cc34b85), second program blind. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. A1's odds are those of the canonical footing. This tests the hidden stars of our reading, not gravity.

## 1. The words

**Fast pairs: THEY BEND AS A1 ASKS, FRAGILE.** Both programs agree, so the word counts. In the first no row changes it; in the second two rows do ("many", "RUWE climbs less").

Share of the 108 fast pairs that hide a close star (A1 asks for all of them):

| | first program | second, blind |
|---|---|---|
| **share, fast** | **0.85 +- 0.30** | **0.65 +- 0.28** |
| "none" worse by (ln L) | 12.4 | 12.3 |
| "all" worse by (the line is 2) | 0.2 | 1.8 |
| share, middle (581 pairs; A1 asks 0.69 / 0.76) | 0.82 +- 0.37 | 0.69 +- 0.26 |

That they bend is firm. How many is not: half to all. Near and far agree.

**Slow pairs: no word.** The first program says MORE THAN A1 ASKS (3.5, the end of its scale), the second AS A1 ASKS (1.2 +- 2.1). The number runs from 0.1 to 4.7 with the rule for RUWE and with how the stars are taken. It cannot be used.

**Without any model:** 4.6 +- 2.1 per cent of the fast pairs changed by over 3 errors, 1.0 per cent of slow pairs like them. The second program, which counts errors in another way, has 11.1 +- 3.2 against 2.5.

## 2. Checks

| | first | second |
|---|---|---|
| C1, planted answers come back | met | met |
| C2, slow pairs as made-up ones | met | met |
| C3, near against far | met | met |
| C4, twins | **NOT MET** | met |

C4 fails because of the slow pairs' number, not because of the fast ones. Given to the fast pairs, the changes of slow twins yield a share of 0.04 +- 0.08, as good as none; phi = 3.5 would ask for 0.36. So the bend belongs to the fast pairs and is no trait of such stars, but phi = 3.5 is wrong. The fast share does not lean on it: with phi held anywhere from 0 to 3.5 it is 0.78 to 0.85.

## 3. Found afterwards, no vote (`wbm30_after.py`)

- **A few pairs carry it, as they should.** Without the five strongest pairs the share drops to 0.44. In made-up skies where every fast pair hides a star it drops to 0.51 as well; where half do, to 0.00 (2 in 100 stay as high as ours).
- **The pairs just over the line bend little.** Speeds 1.7 to 1.9: 0.29 (second program 0.19). From 1.9 on: 1.00 (0.95 in its row "from 1.9"). With all of them hiding a star, chance makes such a gap in 5 of 100 skies. Worth asking again of new pairs.
- **Which orbits:** companions at 10 to 40 au fit best, in both programs. All of them within 10 au is ruled out.

## 4. What it means

- The belief under our best reading, that too fast pairs hide a close star, has now been seen in the stars' own paths. Before, it was only assumed.
- **Our number does not move:** 0.30 +- 0.25 / 0.24 +- 0.22 of the law's boost, LEANS NEWTON, FRAGILE, after the fact. Its weak place is now the slow pairs, where this test cannot count.
- Form B predicts Newton for wide pairs, so this is no win for it.

## 5. What it cannot say

- A single bad measurement makes a pair both fast and changed. The twins speak against a common fault, not against single cases.
- It is blind to companions beyond some 60 to 100 au.
- WBM20 set the population's "share left" partly by large changes in all pairs. It is not a wholly fresh test of that number.
- No companion has been identified, and no list is made here.

**My guess before** was 0.5 +- 0.2, SOME BEND, FEWER. The share came out higher and the word was another.

## Files

`wbm30_sample.py`, `wbm30.py`, `wbm30_read.py` (`read.out`), `known.sh` (`known.out`, `c1.out`), `wbm30_grid.py` (`grid.out`), `wbm30_after.py` (`after.out`), `queue30.sh`, [DEPARTURES.md](DEPARTURES.md), [second_program/SECOND.md](second_program/SECOND.md).
