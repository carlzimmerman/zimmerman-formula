# SWI1, blind second program: CANNOT TELL on both footings

2026-12-23. **Information only: adopts nothing, no gate word moves.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt never pooled. The law is tested on ordinary matter ALONE. Choices: `PLAN.md`, written before any real edge miss.

## Words

| | canonical | alt |
|---|---|---|
| **first word, joined (283)** | **CANNOT TELL**, no row changes it | **CANNOT TELL**, no row changes it |
| SPARC (119) / fresh (164) alone | CANNOT TELL / CANNOT TELL | CANNOT TELL / CANNOT TELL |
| **second word, joined** | **DOES NOT COUNT THE GAS, FRAGILE (s6)** | **DOES NOT COUNT THE GAS, FRAGILE (s6)** |

Each sample alone gives the same second word. Do not quote it without fault 1 below.

## Numbers (dex of speed per factor ten in gas share, false trend taken off, full errors)

| | slope b | with star size | f | halos on star mass, same slope |
|---|---|---|---|---|
| canonical, SPARC | -0.046 +- 0.027 (-1.7) | -0.038 +- 0.028 (-1.4) | 0.18 +- 0.32 | -0.035, -0.039 |
| canonical, fresh | -0.049 +- 0.029 (-1.7) | -0.030 +- 0.030 (-1.0) | 0.08 +- 0.30 | -0.043, -0.043 |
| **canonical, joined** | **-0.047 +- 0.026 (-1.8)** | -0.034 +- 0.027 (-1.3) | **0.13 +- 0.28** | -0.039, -0.041 |
| alt, SPARC | -0.051 +- 0.027 (-1.9) | -0.044 +- 0.027 (-1.6) | 0.17 +- 0.29 | -0.040, -0.044 |
| alt, fresh | -0.053 +- 0.028 (-1.9) | -0.036 +- 0.030 (-1.2) | 0.10 +- 0.28 | -0.047, -0.047 |
| **alt, joined** | **-0.052 +- 0.026 (-2.0)** | -0.040 +- 0.027 (-1.5) | **0.14 +- 0.26** | -0.044, -0.045 |

- Chance is small: 0.010 (SPARC), 0.014 (fresh). The error is made by two entries: star sizes that lean with gas share (0.021, 0.018) and lighter stars at the edge (0.013).
- I let a shift shared by both samples move both. With the samples as independent the joined error is 0.020 (b) and 0.22 / 0.20 (f). The words stay.
- False trends taken off: -0.007 (SPARC), -0.009 (fresh). Weighed inside, the stars do not go with gas share: +0.01 and +0.05 dex per factor ten (canonical).
- Middle edge miss -0.009 (SPARC), -0.020 (fresh); alt -0.018, -0.028. The inside leaves 0.05 and 0.10 dex of freedom to the star factor, so it does weigh the stars.

## Controls: all passed (canonical, 40 made-up samples each)

1. Law true: +0.002 (SPARC), -0.002 (fresh).
2. Star masses wrong by 0.35 per factor ten: edge with listed stars -0.059, -0.061; weighed inside +0.002, -0.003.
3. Gas without extra pull: -0.067, -0.066; f +0.01, -0.01.
4. `mutate`: shuffled gas shares give +0.2 and -1.0 errors (canonical), +0.3 and -1.0 (alt). Plain loops agree with the program to 1e-13 dex (`check.out`).

## Rows, joined

First word: none changes it. b runs from -0.034 (s9) to -0.056 (s7) on canonical, -0.038 to -0.061 on alt. Second word: s6, above 10^10.25, gives CANNOT TELL on both. Fresh alone turns to CANNOT TELL in s3, s4, s6, s10; SPARC alone in s6, s9.

## Faults in the RULES

1. **The two words contradict each other.** f = 1 IS the law. The second word says f = 1 is shut out by about 3 errors (0.13 +- 0.28). The first word finds the slope at f = 1 only 1.8 errors from zero (alt 2.0). The error of f holds near its middle value, not at f = 1. Asking at every f whether its own slope is within 2 errors of zero leaves -0.31 to 1.16 (canonical) and -0.27 to 0.99 (alt). So canonical should read CANNOT TELL, and alt shuts out f = 1 by a hair.
2. **The first word could hardly be anything else.** With the rules' own error, 200 made-up pairs say DO NOT SAVE in 16 per cent (alt 20) when gas truly has no extra pull and never for halos on star mass. They say COULD SAVE in 11 (alt 21) when the law is true. CANNOT TELL is therefore no finding about the law.
3. **One entry has a known sign.** Lighter stars at the edge make the slope deeper (-0.013), so they cannot rescue the law, yet they count against the word.
4. **"Does not count the gas" is not special to gas.** Halos tied to star mass, put through the same steps, give f = 0.14 to 0.28. The real one is 0.13.
5. **"Wrong star masses of any size" is too wide.** One factor per disc is free, within 0.8 dex of the light. A change of star mass per light along the disc is only an error entry.
6. **Random errors of single galaxies are not fixed by the page,** only shifts shared by all. The false trend rests on my own sizes for them (`PLAN.md` 4).

## Attacks, AFTER THE FACT, no word (canonical; alt the same within 0.007)

- **Closest to undoing the word:** the error list. Without the size lean and the edge stars, b is -4.4 errors (alt -4.9), with size -3.1 (-3.8): DO NOT SAVE. Without the size lean alone, -2.8 (CANNOT TELL) and on alt -3.0 (DO NOT SAVE, just).
- **Closest to removing the slope:** star sizes. If true sizes shrink with gas share by 0.10 dex per factor ten, b is -0.028; by 0.20, -0.012; by 0.30, zero.
- **Edges that do not show the pull:** gas-rich edges too slow by 0.05 dex per factor ten would do it all. No sign of it: last ring but one -0.041, only discs flat between the last two rings -0.053, reach of the curve in the fit -0.057, random motions of 12 km/s -0.042.
- **Beam smearing:** needs inner speeds too low by 0.09 dex per factor ten less gas. A strong correction (0.2 times ring step over radius, squared) leaves -0.031 +- 0.020 on fresh; ring step in the fit -0.048.
- **Single distances:** if wrong by 0.12 dex (32 per cent) and not 0.05 to 0.07, -0.028 is left.
- **Gas masses:** half of all gas leaves -0.018, twice gives -0.080. Random gas errors of 0.10 leave -0.040, of 0.15 leave -0.029.
- **Field equation solved (fresh only):** -0.051, with size -0.029. The formula is not to blame.
- None of 200 made-up pairs with the law true lies as low as the real one; 28 to 31 per cent of the halo ones do. This holds for chance only, without the shared errors. WALLABY alone: -0.005 +- 0.048, no information.

## Reading

Free star masses do not make the trend go away: it stays at the size that halos tied to star mass give. But the error list is as large as half the effect, so by these rules nothing is shown. No proof of halos, nor of form B's cold dark energy.

## Departures and blindness

Age against edge miss (section 10) was not done: it needs data I was not given. My made-up SPARC rings are noisier than the real ones (chi squared per ring 0.91 against 0.38), the fresh ones quieter (0.59 against 1.07). After the main run I added one stored output to `blind.py` for the attacks; `main.out` came out identical. I opened no other file of this lane. I counted the entries of its folder without seeing names. The commit title of the frozen criteria was in my starting context; it holds no result.
