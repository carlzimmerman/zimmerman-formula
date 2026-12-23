# Independent review of EMG (2026-12-22)

Own program, written before `emg*.py` were opened; RESULT.md had been read. Kappa = 1/2 stays FITTED; footings never pooled.

## Verdict

| claim | word |
|---|---|
| Counted halos give the discs' a0, untuned | **CONFIRMED WITH CORRECTIONS**: within about 30 per cent, not 2 |
| Slope and more scatter than one exact law | **CONFIRMED WITH CORRECTIONS**: scatter yes, slope hangs on the relation |
| Ripples alone give kappa 0.3 to 0.6 | **OVERTURNED as worded**: only reading C uses ripples alone |
| Ripples set a0, not empty space | **CONFIRMED WITH CORRECTIONS**: half the story for discs |
| The law must go | **OVERTURNED as worded** |
| TRADE | **CONFIRMED** |

## 1. How wide is a0?

149 galaxies, star weight 0.5, sky 1.13e-10. Eight relations, three concentrations:

| halo | a0, 1e-10 | over the sky's | within 10 per cent |
|---|---|---|---|
| untouched (EMG) | 0.79 to 1.23 | 0.70 to 1.09 | 4 of 8 |
| squeezed by the disc | 1.18 to 1.70 | 1.04 to 1.51 | 2 of 8 |
| reshaped by outflows (Di Cintio 2014) | 0.97 to 1.12 | 0.86 to 0.99 | 7 of 8 |

- EMG's choice: 1.09, ratio 0.96, upper half of its set. Late-type relations: 0.71, 0.77, 1.01. The choice helped a little.
- Concentrations matter by 2 per cent. Star weights 0.4 to 0.6, first two rows, also without scatter averaging: ratio 0.52 to 2.28.
- Slope with mass, untouched: -0.07 to +0.07. No mark of halos.

## 2. Which do the discs prefer?

SPARC's errors integrated out on both sides; errors shared along a curve fitted on both; halos add mass and concentration with published scatter. -2 ln L, law with free a0 minus halos with nothing free; above 0, halos ahead:

| halos | all | outer half | quality 1 | larger errors |
|---|---|---|---|---|
| Moster, untouched | +1 +- 105 | +251 +- 69 | -48 +- 82 | -151 |
| Behroozi 2019, star-forming | +159 +- 117 | +346 +- 71 | +81 +- 94 | +7 |
| Moster, squeezed | -148 +- 86 | +192 +- 68 | -131 +- 71 | -238 |
| Moster, outflows | **+851 +- 134** | +321 +- 84 | +515 +- 103 | +720 |

- **EMG's halos against the law: a draw, FRAGILE.** Neither is right: made-up skies give -473 +- 39 if the law is exact, +1009 +- 101 if those halos are true.
- **Halos reshaped by outflows win in every cut.** That recipe comes from simulations with outflows, not from ripples.
- A free spread of a0 (0.33 dex) gains the law 176.
- DSC1 (law leads by 48 in outer speeds), LNG1 and PA7 (untouched halos fail on scatter) lean the other way; I use whole curves and let each halo vary. EMG should cite them.

## 3. Made or constant?

Expected signals went to disk before the sky was read. LCT1 tested size without a halo forecast.

| residual against form B | law | untouched | outflows | sky |
|---|---|---|---|---|
| outer half, against size | -0.01 | -0.01 to +0.04 | -0.03 to +0.04 | -0.11 +- 0.06 |
| **inner minus outer, against size** | -0.01 | +0.22 to +0.24 | +0.10 to +0.20 | **+0.10 +- 0.06** |
| the same, against mass | 0.00 | -0.07 to -0.04 | +0.02 to +0.07 | +0.02 +- 0.01 |
| the same, mean | -0.01 | +0.06 to +0.08 | -0.09 to +0.01 | -0.04 +- 0.01 |

- The usual size test has no power. The best one lands between: 1.9 errors from the law, 2.4 from untouched halos. **CANNOT TELL.**
- **EMG's untouched halos fail inside**, by 8 to 10 errors in the mean: the old cusp problem. Blurred beams push the same way and were not modelled.
- Outflow halos miss the outer trend with mass by 3 to 4 errors.

## 4. Ripples or empty space?

Published concentrations give a0 powers 0.75 to 0.83 in A_s and +0.07 to +0.13 in the vacuum; kappa -0.43 to -0.37. EMG's powers hold, but:
- 0.76 belongs to A_s; in sigma8 it is about 1.5. Kappa's vacuum power is mostly its definition (-1/2).
- For discs a0 goes as halo mass^0.67 at given stars. How well galaxies make stars matters too.
- **Left out of EMG's page:** with counted stars its own program gives reading F kappa 1.46 / 1.21, and no E (`emg3.out`, part 4).

## 5. The cost

- **The law need not go.** Adding both counts twice, but in OVL1's equation the stronger pull wins without double counting. Beside a full halo the law then has little left to do.
- **The lone-lens objection is weak.** 429 is for halos cut at R200 with nothing round them; OVL1's most realistic set-up gives 226. Form B misses the line of 74 too (199 / 196). ENV2: 85 per cent of these lenses have a forbidden neighbour.

## Corrections, by weight

1. Report F = 1.46 / 1.21; limit "ripples alone" to C.
2. Give the range of a0.
3. Say that untouched halos fail in inner discs.
4. "The law need not go"; soften the lens line.
5. Drop the slope as a mark of halos; cite DSC1, LNG1, PA7, LCT1.

## Uncertain

The law is used in its round form. My outflow recipe was first coded wrongly, then repaired and checked by integration; outflow rows of `rev2.out` are void. Star weights 0.4 and 0.6 in part 2 were stopped early. Moster, Behroozi 2013 and Di Cintio parameters are from memory; the others were read in arXiv 1806.07893, 1401.7329, 2001.02230, 1408.5407, 1509.06762. Control: planted halos fail the law (exit 1).
