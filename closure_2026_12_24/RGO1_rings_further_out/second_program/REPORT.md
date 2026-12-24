# RGO1, second program: report

Written from `FROZEN_CRITERIA.md` and the ring store alone. The first program, its outputs and its reading were not opened or seen. The old discs' answer from EQP1 (-0.161 / -0.165) was known, because the rules state it.

**Lane word by this program: NOT SHOWN.** The new discs say DOES NOT REPEAT on both footings.

## Order of work
The lines were set on made-up skies and saved in `rgo1b_lines.json` before any real speed was fitted. The first run of the skies stopped at a row with no discs (no new disc has an image). That row was then skipped and the skies run again, with no setting changed. After the reading only the attack code was added; the lines file came out identical when run again.

## Way of fitting
Ring by ring, with each disc's level taken out exactly and a random slope with radius for each disc. The curve in pull is a spline of many knots with a smoothness penalty, about 8 free numbers. Student-t weights by disc. Errors from 400 redraws of whole discs. Lines from 100 skies per truth. The skies' sizes not fixed by the rules are this writer's choice: own wiggles 0.02 dex, star weight drift 0.07 dex per factor ten, blur up to about 0.04 dex at one beam. Halo skies use the Moster and Behroozi recipes written from memory.

## Reading

| set | footing | d | discs | law line | repeat line | word |
|---|---|---|---|---|---|---|
| new | canonical | +0.058 +- 0.044 | 82 | -0.076 | -0.072 | DOES NOT REPEAT |
| new | alt | +0.049 +- 0.043 | 81 | -0.070 | -0.082 | DOES NOT REPEAT |
| all | canonical | -0.125 +- 0.020 | 322 | -0.026 | -0.125 | below the law line; AS HALOS MAKE IT |
| all | alt | -0.123 +- 0.019 | 319 | -0.027 | -0.131 | below the law line; AS HALOS MAKE IT |
| old, beside | canonical | -0.154 +- 0.018 | 240 | | | EQP1's slope found again |
| old, beside | alt | -0.151 +- 0.019 | 238 | | | EQP1's slope found again |

The new discs also lie above the first program's own lines as printed in the rules (-0.129 / -0.095 and -0.127 / -0.105).

## Suspects, all discs (canonical / alt)

| row | d canonical | its line | d alt | its line |
|---|---|---|---|---|
| rings within 1.5 beams out | -0.115 +- 0.021 | -0.032 | -0.117 +- 0.020 | -0.031 |
| last ring out | -0.105 +- 0.021 | -0.030 | -0.107 +- 0.020 | -0.032 |
| full field equation | -0.230 +- 0.023 | -0.026 | -0.228 +- 0.022 | -0.027 |
| stars lighter outward | -0.123 +- 0.022 | -0.026 | -0.122 +- 0.020 | -0.027 |
| gas 0.15 dex heavier | -0.145 +- 0.019 | -0.026 | -0.141 +- 0.019 | -0.027 |
| stars 0.15 dex heavier | -0.095 +- 0.020 | -0.026 | -0.093 +- 0.020 | -0.027 |
| images only (old discs only) | -0.121 +- 0.022 | -0.034 | -0.123 +- 0.022 | -0.034 |
| SPARC alone | -0.107 +- 0.024 | -0.035 | -0.109 +- 0.023 | -0.034 |
| Apertif and WALLABY alone | -0.203 +- 0.040 | -0.051 | -0.191 +- 0.044 | -0.062 |
| tilt 45 to 75 | -0.115 +- 0.028 | -0.035 | -0.110 +- 0.029 | -0.036 |
| above 10^9.5, stars and gas | -0.154 +- 0.020 | -0.037 | -0.152 +- 0.019 | -0.038 |
| beyond two disc lengths | -0.218 +- 0.022 | -0.044 | -0.225 +- 0.022 | -0.045 |

None takes it away on either footing. In the new discs, 8 of 8 voting rows (canonical) and 7 of 8 (alt) lie above their law line; the eighth, the full equation, is below by 0.001.

## Beside the word
- Gas share x log10(ring over disc length), both in the fit, all discs: +0.033 +- 0.023 / +0.034 +- 0.024; d stays at -0.132 / -0.130. New discs: +0.075 +- 0.061 / +0.106 +- 0.057.
- "Outward" read as falling pull instead, all discs: +0.038 +- 0.014 / +0.038 +- 0.013. New discs: +0.077 +- 0.055 / +0.090 +- 0.050.
- New less old, one fit with one curve: +0.097 +- 0.025 / +0.093 +- 0.023.

## After the word: attacks
1. **The curve matters most.** If the new discs must share the old discs' curve in pull, their d is -0.041 +- 0.032 / -0.042 +- 0.029. Against lines made the same way that would read REPEATS, WEAKER. Alone, with their own curve as the rules ask, they read DOES NOT REPEAT under a stiffer curve, a looser curve, and two other ways of weighting. Both ways the new discs are weaker than the old by about four errors.
2. **Few discs carry the new number.** Leaving out the ten discs that raise d most gives -0.094 / -0.100, a one-sided cut; leaving out ten at each end gives +0.033 / +0.031. The largest pulls are nearby gas-rich dwarfs: DDO154, NGC4068, UGC00891, NGC3741.
3. **It is the light new discs that disagree.** Below 10^9.5: new +0.073 +- 0.052 / +0.061 +- 0.048 (45 / 43 discs), old -0.148 +- 0.032 / -0.145 +- 0.034 (50 discs). Heavy new discs are too few to say; what they show leans the old way. Over all discs d steepens with mass by -0.084 +- 0.021 / -0.082 +- 0.020 per factor ten, so one d for every kind of disc is a poor description.
4. **False patterns tried on all discs.** Letting the curve tilt or bend with star density and mass: no change. Putting back a push of 8 km/s from gas motions: no change. Every warp slowing the last ring by 0.03 dex: accounts for -0.027 only. None makes the old pattern.
5. **Edge-on discs are not the cause.** New discs at tilt 30 to 75: +0.086 +- 0.044 / +0.067 +- 0.057.
6. **Real discs are noisier than the skies**, by 1.17 / 1.21 (new) and 1.54 / 1.41 (all). Lines widened by that leave the new discs at DOES NOT REPEAT.

## Doubts about the rules and the store
- The full equation row cannot take the pattern away. The full equation makes the law faster outward than the formula, so using it moves d by about -0.11 whatever the discs do. For the same reason, if the full equation is the true law, the formula should read about +0.12, not 0.
- No new disc has an image, so the images row tests old discs only.
- 45 of the 82 new discs lie below 10^9.5, against 50 of 240 old. The new sample is mostly a test of light discs.
- "Above 10^9.5" does not say which mass. Stars and gas was used; stars alone gives -0.157 / -0.158 on all discs, the same answer.
- Level, distance and tilt errors drop out of d, and so does the disc length except through the cut at one disc length. d is in truth a slope with radius inside each disc.

NOT SHOWN says the pattern did not repeat in the new discs. It does not say the law is right: the new d has an error of 0.04, and the old discs still show the pattern.

Rerun: `python3 -W ignore -B rgo1b.py lines`, then `read`, then `after`. All printed output is in `rgo1b.out`.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
