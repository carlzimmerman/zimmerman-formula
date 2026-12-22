# LDR3, halo-line check: how much does the ordinary halos' line hang on UniverseMachine?

2026-12-22. Written without opening the real galaxies' result or the second program. No real companion speed was read. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled; canonical unless said.

**In plain words.** The line hangs on the simulation, and UniverseMachine sits on the steep side. Two things make it steep: its halo masses (13 sources give a slope b from +0.85 to +2.22, and UniverseMachine's +1.88 is above the mean of +1.59) and the way its small companions move in small halos (worth about 0.25). No source comes near b = 0. Lonely galaxies do have a flatter relation than all centrals, and the lane's line already contains that. We would make the halo line less steep by **0.4** and give it an error of its own of **0.40**, on top of the lane's common 0.20. With that error the lane can still find ordinary halos, but it can hardly confirm the law any more.

b = slope of ln(need / held) per dex of star mass; level = exp(a) at 10^11. "Both" = 0.72 B + 0.28 C, the weights the lane's errors give.

## 1. UniverseMachine by itself (`hl_step1_um.out`, `hl_step1b_parts.out`)

| no extra noise, log star mass | 10.3 | 10.6 | 10.9 | 11.1 | 11.3 | 11.5 to 11.8 | slope 10.6 to 11.6 |
|---|---|---|---|---|---|---|---|
| all quenched centrals, median log virial mass | 12.11 | 12.40 | 12.70 | 13.04 | 13.50 | 14.01 | 1.52 |
| lonely (the lane's rule) | 12.08 | 12.32 | 12.57 | 12.80 | 13.14 | 13.51 | **1.10** |
| half spread, lonely | 0.20 | 0.24 | 0.26 | 0.28 | 0.31 | 0.32 | (1.05 with 0.1 dex) |

**Halos alone do not give the lane's b.** Companions that trace NFW halos of these same masses (Jeans step, same law tables, same floor):

| | B, 0 dex | B, 0.1 dex | C, 0 dex | C, 0.1 dex |
|---|---|---|---|---|
| the simulation's own companions (the lane) | +1.82 +- 0.12 | +1.57 +- 0.13 | +2.05 +- 0.21 | +1.72 +- 0.32 |
| NFW halos, one companion profile for all | +1.25 +- 0.08 | +1.04 +- 0.04 | +1.40 +- 0.07 | +1.54 +- 0.11 |
| NFW halos, companions NFW in each | +1.48 +- 0.08 | +1.26 +- 0.04 | +1.55 +- 0.07 | +1.67 +- 0.11 |

- Orbits (+-0.3) move b by 0.04 or less. Companions that fade at 1.3 virial radii bring B to +1.64.
- Foreground is not the cause: only companions truly inside the virial radius still give +1.96 with their own speeds and +1.01 with NFW speeds.
- The cause is slow companions in small halos. In quenched hosts of 10^12.1 the middle speed is 0.87 of the NFW one, at 10^13.4 it is 1.08. **Simba does not show this** (1.09 and 1.09). The difference is worth +0.36 +- 0.20 in b (`hl_step2b_speeds.out`). The rms speed hides it (+0.06 +- 0.10). Which simulation is right we cannot say.
- b = 0 needs lonely halos that rise only as star mass to the 0.7. Each 0.1 in that power moves b by 0.3 to 0.4.

## 2 and 3. Other sources through the same machinery (`hl_step3_sources.out`)

**How.** UniverseMachine's hosts are weighted at each star mass until its quenched centrals have the source's halo masses (all converted to virial mass). The chance to be lonely, the companions, their motions and the floor stay the simulation's. Unweighted, it gives the lane's own numbers back exactly. "Halo slope" is taken between 10^10.75 and 10^11.4: the source's galaxies, then the lonely ones.

| source | halo slope, all / lonely | b, 0 dex: B, C, both | b, 0.1 dex, both | level B, C |
|---|---|---|---|---|
| **UniverseMachine (the lane)** | 1.69 / 1.27 | +1.82, +2.05, **+1.88** | **+1.61** | 0.82, 0.76 |
| Simba's masses | 1.86 / 1.44 | +2.30, +2.01, +2.22 | +1.85 | 0.71, 0.76 |
| Wang+ 2021, HSC lensing | 1.95 / 1.36 | +2.15, +2.31, +2.19 | +1.85 | 0.78, 0.73 |
| Zu & Mandelbaum 2016, SDSS lensing and clustering | 1.74 / 1.29 | +1.98, +1.96, +1.97 | +1.61 | 0.75, 0.72 |
| Mandelbaum+ 2006, SDSS lensing | 1.91 / 1.28 | +2.21, +0.91, +1.85 | +1.25 | 0.51, 0.64 |
| Rodriguez-Puebla+ 2015, counts and clustering | 1.77 / 1.22 | +1.92, +1.43, +1.78 | +1.37 | 0.59, 0.62 |
| More+ 2011, satellite speeds | 1.40 / 1.13 | +1.40, +1.58, +1.45 | +1.23 | 0.90, 0.83 |
| Velander+ 2014, CFHTLenS lensing | 1.37 / 1.01 | +1.49, +1.33, +1.44 | +1.03 | 0.67, 0.64 |
| Mandelbaum+ 2016, SDSS lensing, MPA/JHU masses | 1.67 / 1.15 | +1.39, +1.43, +1.40 | +1.17 | 0.63, 0.62 |
| Dutton+ 2010, compilation | 1.33 / 1.01 | +1.29, +1.40, +1.32 | +1.04 | 0.75, 0.71 |
| Bilicki+ 2021, KiDS lensing | 1.26 / 0.99 | +1.13, +1.31, **+1.18** | **+0.94** | 0.80, 0.74 |
| Wojtak & Mamon 2013, satellite speeds, *isolated* reds | 1.18 / 1.08 | +1.10, +1.41, **+1.18** | **+1.07** | 1.11, 1.01 |
| Zhang+ 2022, our own subtraction (see below) | 1.22 / 0.92 | +0.88, +0.77, +0.85 | +0.54 | 0.52, 0.53 |

- **All 13:** b +1.59, spread 0.42 (0.1 dex: +1.27, spread 0.38). ln level -0.34, spread 0.20. The 11 published ones lie 0.37 below UniverseMachine (0.30 without Zhang+).
- **Errors.** From a source's own errors: 0.06 to 0.25. Sampling: about 0.15 (B) and 0.25 (C), shared by all rows, because all use the same hosts; above 10^11.5 the weights are worth only 30 to 90 hosts.
- **Spread of halo mass.** Three sources give one. Using it moves "both" to +1.75 (Zu & Mandelbaum), +1.39 (More+) and +2.52 (Rodriguez-Puebla+).
- **Star-mass scale.** If a source's masses should be 0.1 dex larger on DESI's scale, b falls by 0.1 to 0.6. By number of galaxies, DESI's scale is 0.1 above kcorrect masses and level with MPA/JHU ones (`hl_scale.out`), so the MPA/JHU row is the one to use for Mandelbaum+ 2016 (kcorrect: +1.78, or B +1.34 once moved by 0.1).
- **NFW speeds** instead of the simulation's lower B by 0.09 to 0.34 (mean 0.25) for every source.
- **Alt:** b +0.02 to +0.15 higher.
- The 0.1 dex column is generous for published relations: their star masses already carry real noise.

**Simba directly** (`hl_step2_simba.out`; 147 Mpc box, z = 0.19, the lane's rule, three axes): lonely slope 1.33 against 1.68 for all its quenched centrals. Its own companions give B +1.31 +- 0.50 and C +1.89 +- 0.77 (0.1 dex: +0.75 +- 0.39 and +1.63 +- 0.80), level 0.93. Too few galaxies to decide anything.

**Should lonely galaxies be flatter than all centrals? Yes.** At a given star mass the heaviest halos hold bright companions, so the rule removes them, and most of all at high star mass. UniverseMachine: 1.52 to 1.10. Simba: 1.68 to 1.33. The one measurement with nearly the lane's rule (Wojtak & Mamon, a gap of 1.5 mag) is among the flattest, and its authors blame that rule for the 0.2 dex lower masses at the top. (Wang+ also say "isolated", but only ask for the brightest galaxy within 1 Mpc; that is what we call a central.) A relation of *all* centrals must therefore not be laid on lonely galaxies as it stands: that would give b of +1.3 to +3.5.

## 4. What the lane should do

1. **Smallest credible b: about +1.2 without extra noise, +0.9 to +1.1 with 0.1 dex** (Bilicki+; Wojtak & Mamon). With NFW speeds as well, about +0.9 without extra noise (B); with 0.1 dex it would be near +0.8, a guess from the same drop. The lowest number found anywhere is +0.54 (Zhang+, 0.1 dex), from masses the paper does not print. Ordinary halos do not give b = 0.
2. **Less steep by 0.4:** 0.3 for the halo masses, 0.1 for the motions (half of what they are worth). That is B +1.4, C +1.65; with 0.1 dex B +1.2, C +1.3. Keep the level.
3. **Error of the halo line: 0.40 in b, for the halos alone,** beside the common 0.20 (spread of sources 0.35 to 0.4, motions 0.2). Level 0.20 instead of 0.15.
4. **What it does to the words** (`hl_step4_judge.out`, 4,000 invented skies each; share called law / halos):

| truth | the lane's line | line moved by 0.4 | moved, with the new errors |
|---|---|---|---|
| the law | 93 / 0 | 72 / 0 | **7** / 0 (93 cannot tell) |
| UniverseMachine's halos | 0 / 97 | 0 / 96 | 0 / 99 |
| Wojtak & Mamon halos, 0 and 0.1 dex | 3 / 42 and 8 / 35 | 1 / 54 and 2 / 43 | 0 / 67 and 0 / 51 |
| Bilicki+ halos, 0 and 0.1 dex | 2 / 56 and 10 / 31 | 1 / 64 and 3 / 40 | 0 / 66 and 0 / 44 |

- **"Ordinary halos' line" is safe:** the law never gets that word (0.1 per cent at most).
- **"One curve of the law" is less safe than the criteria say.** They promise a wrong word in 0.3 per cent or less. If real halos follow the flattest credible sources it is 2 to 10 per cent. It would then speak against UniverseMachine's halos, not against ordinary halos in general.
- The criteria are frozen, so the word should stay as the frozen rule gives it. This belongs beside it as a counted row, and a word it changes should be called FRAGILE.

## Limits
The chance to be lonely comes from UniverseMachine in every row; Simba's flattening is similar. Companion numbers and floor are the simulation's too. Velander+ and Bilicki+ look at higher redshift (0.2 to 0.4; 0.1 to 0.5). Conversions assume NFW halos with Dutton & Maccio 2014 concentrations at z = 0.1.

## Sources (numbers in `hl_sources.py`)

| source | where | halo mass; star mass, h |
|---|---|---|
| Mandelbaum+ 2016, 1509.06762 | Tables 1, B1; brightest within 1 Mpc and 1000 km/s, corrected by the authors to all red centrals | mean M200m, h^-1; kcorrect or MPA/JHU, Chabrier, h 0.673 |
| Mandelbaum+ 2006, astro-ph/0511164 | Table 3, early types | 180 x mean density, h^-1; Kroupa, h 0.7 |
| Zu & Mandelbaum, 1505.02781 and 1509.06758 | Table 2 of each, halo quenching. Their exp is read as a power of ten; as e it misses their own Figure 16 | M200m, h^-1; MPA/JHU, h^-2 |
| More+ 2011, 1003.3203 | Table 3, red centrals | M200m, h^-1; Bell+ 2003, h^-2 |
| Rodriguez-Puebla+ 2015, 1408.5407 | red centrals | virial; Chabrier, h 0.7 |
| Bilicki+ 2021, 2101.06010 | Table 3, red | M200m, h^-1; Chabrier, h^-2 |
| Wojtak & Mamon 2013, 1207.1647 | Table 2, red; 1.505 mag brighter than all within 1 Mpc and 1500 km/s | M100c; MPA/JHU, Chabrier |
| Dutton+ 2010, 1004.4626 | eq. 3, Table 2, early types | M200c, h^-1; Chabrier, h^-2 |
| Velander+ 2014, 1304.4265 | eq. 11, red | M200c; h 0.7 |
| Wang+ 2021, 2104.05355 | eq. 7, Table 2, red isolated centrals | M200c; Chabrier, faint outskirts added |
| Zhang+ 2022, 2112.04777 | Table 1, all and star-forming centrals. **The masses of quiescent ones are ours, by subtraction with their counts**; the lensing column alone gives +0.90 and +0.59 (`hl_step3b_zhang.out`) | M200m, the galaxy's own stars included; MPA/JHU |
| Li & White 2009, 0901.0706 | Table 1, for the star-mass scale only | kcorrect, h^-2 |

**Checks.** The library gives the lane's lines back to four digits (`hl_control.out`). The lane's pairs were made again from the box and give +1.82. The lane's judge and ours give the same word on 200 of 200 skies. **Order:** `hl_extract`, `run_pairs.sh`, `hl_step1_um`, `hl_step1b_parts`, `hl_step2_simba`, `hl_step2b_speeds`, `hl_step3_sources` (0, 1, 2, join), `hl_step3b_zhang`, `hl_step4_judge`.
