# WBJ4 result: FEWER THAN ASSUMED, both samples: the motions of our pairs change far too rarely

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** **the shares are now 0.054 +- 0.011 near and 0.085 +- 0.025 far** ([ADDENDUM_A.md](ADDENDUM_A.md)); the word stays.

2026-12-23. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Rules: `FROZEN_CRITERIA.md`, committed alone before any program.

A hidden star that circles within a few decades bends its host's path. Gaia's motion over 34 months (DR3) then differs from that over 66 months (DR4).

## Numbers

| | U, 7,416 pairs inside 250 pc | R, 12,939 pairs at 250 to 500 pc |
|---|---|---|
| pairs whose motion changes by more than 3 errors | 1.7 % | 1.8 % |
| a pair with a hidden star of the published mix would do so | 33 % of the time | 24 % |
| **so at most this share hides such a star** | **0.044 +- 0.009** | **0.063 +- 0.019** |
| line at 4 / at 5 errors | 0.027 / 0.010 | 0.026 / 0.011 |
| star by star (added, see `DEPARTURES.md`) | 0.064 +- 0.018 | 0.072 +- 0.021 |
| inner orbits from 1 day / hidden stars dark | 0.055 / 0.034 | 0.078 / 0.048 |
| **word** | **FEWER THAN ASSUMED** | **FEWER THAN ASSUMED** |

- WBJ1 and TRIP1 assume 0.179 of the published mix. That would make 6 / 5 per cent of the pairs change; 1.7 / 1.8 are seen, and noise with long tails can only have added to that.
- The likely reason: Gaia's quality cuts have already thrown out the pairs whose hidden star shows. What is left is not the published mix.
- **The changed pairs do not carry the excess.** Without them the value moves by -0.0075 in U and by +0.0025 / 0 in R.

## Together with the speeds (afterwards, no vote)

[WBJ3](../WBJ3_hidden_share_from_speeds/RESULT.md) needs a share of 0.25 near and 0.46 far to explain the fast pairs; 0.04 and 0.06 are seen here. Both can hold only if the hidden stars left are of the kind this test cannot see. So WBJ3's fit was done again with such stars alone (`wbj4_after.py`):

| hidden stars allowed | share needed, U / R | fit against the published mix |
|---|---|---|
| published mix | 0.26 / 0.46 | |
| only those whose change stays unseen | 0.32 / 0.53 | as good |
| of these, only periods above 30 years | **0.14 / 0.25** | as good in U, a little better in R |

**So the picture that holds together: about one near pair in seven and one far pair in four hides a star on a slow inner orbit.** It is a possibility, not a finding: nothing here shows that these stars exist. R still does not fit well in any of these.

**It can be tested.** Such stars circle about 8 au and more from their host, typically 34 au. Inside 250 pc three in four of them would stand more than 0.1 arcsec from it, against 28 per cent of the published mix. Gaia itself should already have seen those beyond about half an arcsecond, a quarter of them.

## Checks

K2 passes (noise gives 0.25 per cent). K3 passes (0.167 and 0.161 read back for a planted 0.179). **K1 fails as written:** 43 per cent of DR4PMA1's 170 pairs pass the line here, not 80, because this measure adds both stars' errors; above 5 errors 88 per cent pass, and 100 per cent star by star. The prediction uses the same measure, so the share is not touched.

Gaia's stated errors of the motion change are 1.23 to 1.54 times too small, more so for bright pairs; taken out bin by bin.

Guess beforehand: FEWER, 0.05 to 0.10. Right word, share a little lower.

## Files

`wbj4.py`, `wbj4_after.py`, their `.out` and `.json` files, `DEPARTURES.md`. DR3's frame corrected after [Cantat-Gaudin and Brandt 2021](https://arxiv.org/abs/2103.07432).
