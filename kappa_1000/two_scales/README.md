# The closest derivation, repaired and put to galaxies

**kappa is still NOT DERIVED.** The one line of reasoning that gives a number near the measured one needs two scales in the law. Galaxies want one. With one scale the same reasoning gives a kappa three times too large.

25 December 2026, on Carl's request. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; footings never pooled. Canonical footing only: the vacuum's own expansion rate.

## Why this route
An energy of empty space can be added to the action without touching a0 ([VAC1](../../closure_2026_12_22/VAC1_energy_of_empty_space/RESULT.md) proves it in four limits). So kappa can come only from

1. a reason that forbids that addition, which means solving the problem of the vacuum's energy for ordinary matter too; or
2. a0 being an **answer to the expansion itself**. Then an added energy speeds up the expansion and takes a0 along with it.

Verlinde's counting of the horizon's entropy (2017) is the best known case of the second. It gives a0 = cH/6, kappa = 0.482. But it proves only "at most", and its own extra pull fits the insides of galaxies badly (rows K038, K039, K489 of the register).

## The repair
His counting holds two scales, not one. With g_c the extra pull and g_N that of ordinary matter:

- the extra pull can never pass cH/2: e = g_c/(cH/2);
- ordinary matter takes the share f = g_N/(3cH/2) of the vacuum's entropy; at equality e^2 = f.

One step was added here and is **not proved**: only what is not used up can still respond, e^2 = f (1 - e). That gives

    g_c^2 + alpha g_c g_N = a0 g_N,     a0 = cH/6,     alpha = 1/3,

a law with no free number in it. Form B is the same line with alpha = 1. So alpha can be measured.

## What galaxies say
147 SPARC galaxies, 2,696 places, star weights free around the usual values. The prediction and the line for passing were [written down first](LINE_FIRST.md), though not committed before the run.

| | alpha, with a0 = cH/6 | 1/3 is off by |
|---|---|---|
| [first program](ceiling.out): one star weight for all | 1.02 +- 0.23 | 2.9 errors from the best fit |
| the same, distances as published | 0.84 +- 0.19 | 2.5 |
| [second program](second.out): every galaxy its own star weight and shift | 0.85 +- 0.14 | 3.7; reached in none of 2,000 redraws |

**Word: STRAINED by the line written first, past failing in the second program.** Verlinde's form without the added step (alpha = 0) does worse in both.

- **Right size, wrong shape:** cH/6 needs alpha = 1/3.
- **Right shape, wrong size:** alpha = 1 means that one scale does both jobs. The counting then gives cH/2, kappa = 1.447, far worse in the second program (551 in -2 ln L).

**Worth keeping:** the ceiling of the extra pull and the scale of the weak-pull law are the same number to 15 to 25 per cent. That is form B's shape, asked of the data and not assumed. It belongs to a medium with one scale in it, and any derivation must give both jobs to one number.

## Limits
- The added step is one choice among several; another could give another alpha. A pass would not have been a proof.
- Star weights and distances carry most of the error. No outside pulls, no exact disc field: the simple line is used at every place.
- One data set. The two programs share it, not their code.

To repeat: `python3 -B ceiling.py`, `python3 -B second.py` (seconds; the public SPARC tables are not in the repo; they are looked for in `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc`, or in the folder named by `SPARC_DIR`).

*Termination line: the closest derivation with two scales; kappa not derived; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.*
